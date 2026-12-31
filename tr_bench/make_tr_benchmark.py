import re
from functools import partial
import joblib
import numpy as np
import pandas as pd
from tqdm import tqdm
import pastri.trlib as trlib
from pastri.instability_caller import make_msa
from tqdm.contrib.concurrent import thread_map
from truvari.phab import VCFtoHaplotypes, parse_regions

# Threads
N_WORKERS = 15
# Minimum basepair difference of non HG005 alleles to consider them a 'somatic' change
MIN_DIFF = 10

###
# Harmonization code
###
GAPS = "-."

def lift_annos(annos, msa_seq, orig_seq):
    """Convert 0-based, end-exclusive ungapped coordinates to MSA columns."""
    # pos[i] = MSA column of the i-th base of the ungapped sequence
    pos = [col for col, base in enumerate(msa_seq) if base not in GAPS]

    ungapped = "".join(msa_seq[col] for col in pos)
    if ungapped.upper() != orig_seq.upper():
        raise ValueError("MSA row without gaps does not match orig_seq")

    lifted = []
    for a in annos:
        start, end = a["start"], a["end"]
        if not 0 <= start < end <= len(pos):
            raise ValueError(f"Annotation out of range: {a}")
        a['motif'] = trlib.canonical_motif(a['motif'])
        lifted.append({
            **a,
            "start": pos[start],
            "end": pos[end - 1] + 1,  # last base + 1, so trailing gaps are excluded
            "orig_start": start,
            "orig_end": end,
            "cn": (end - start) / a['period']
        })
    return lifted


def lift_all(msa, origs, annos):
    """All three arguments are dicts keyed by sequence ID."""
    if len({len(row) for row in msa.values()}) != 1:
        raise ValueError("MSA rows have different lengths")
    return [
        {**a, "seq_id": sid}
        for sid in msa
        for a in lift_annos(annos.get(sid, []), msa[sid], origs[sid])
    ]


def group_loci(lifted):
    """Group annotations that overlap in MSA space."""
    loci = []
    for a in sorted(lifted, key=lambda a: a["start"]):
        if loci and a["start"] < loci[-1]["end"]:
            loci[-1]["end"] = max(loci[-1]["end"], a["end"])
            loci[-1]["annos"].append(a)
        else:
            loci.append({"start": a["start"], "end": a["end"], "annos": [a]})
    return loci


###
# Parallel code
###

def parse_seq_id(seq_id):
    d = re.split(r"_|:|-", seq_id)
    if len(d) == 5:
        sample, haplotype, chrom, start, end = d
    elif len(d) == 4:
        sample, chrom, start, end = d
        haplotype = 0
    else:
        raise ValueError(f"Unexpected sequence ID: {seq_id!r}")
    return sample, haplotype, chrom, start, end


def process_region(item, m_name):
    region, seq_dict = item

    names, msa = make_msa(list(seq_dict.items()))

    msas, origs, annos = {}, {}, {}
    for name, row in zip(names, msa):
        msas[name] = row
        origs[name] = row.replace("-", "")
        hits = trlib.detect_trs_trf(origs[name], m_name)
        annos[name] = trlib.harmonize_regions(hits)

    rows = []
    for sub_region, locus in enumerate(group_loci(lift_all(msas, origs, annos))):
        for anno in locus["annos"]:
            sample, haplotype, chrom, start, end = parse_seq_id(anno["seq_id"])
            rows.append({
                "chrom": chrom,
                "start": start,
                "end": end,
                "region": region,
                "sub_region": sub_region,
                "sample": sample,
                "haplotype": haplotype,
                "motif": anno["motif"],
                "copies": anno["cn"],
            })
    return rows

def should_check(seqs):
    """
    Returns True if there's at least a MIN_DIFF in lengths between the longest/shortest allele
    and HG005 has two alleles that are homozygous
    """
    lens = sorted([len(s) for n,s in seqs.items() if not n.startswith('ref')])
    size_change = (lens[-1] - lens[0]) >= MIN_DIFF

    keys = [_ for _ in seqs.keys() if _.startswith("HG005")]
    is_homozygous = len(keys) == 2 and len(seqs[keys[0]]) == len(seqs[keys[1]])
    return size_change and is_homozygous

def make_TNs(haps):
    """
    # Make True Negative Regions
    """
    TNs = []
    for k, v in haps.items():
        germ_l = set()
        soma_l = set()
        # Get all  the lenths
        ref_len = None
        for name, seq in v.items():
            if name.startswith('ref'):
                ref_len = len(seq)
            elif name.startswith("HG005"):
                germ_l.add(len(seq))
            else:
                soma_l.add(len(seq))
        if not (soma_l - germ_l):
            status = "HOM" if len(germ_l) == 1 else "HET"
            g = np.array(list(germ_l)) - ref_len
            if np.any(g > 0) and np.any(g < 0):
                expcon = "BAL"
            if np.any(g < 0):
                expcon = "CON"
            elif np.any(g > 0):
                expcon = "EXP"
            elif np.all(g == 0):
                expcon = "REF"
            else:
                expcon = 'UNK'
            TNs.append([k, status, expcon, ",".join(map(str, g))])
    TNs = pd.DataFrame(TNs, columns=['region', 'GT', 'status', 'deltas'])

    print(TNs['status'].value_counts())
    # Can only benchmark homozygous because of the phased calling of the pipeline

    possible_TNs = TNs[TNs['GT'] == 'HOM']
    print(possible_TNs['status'].value_counts())
    sub0 = possible_TNs[possible_TNs['status'].isin(["EXP", "CON"])]
    sub1 = possible_TNs[possible_TNs['status'] == 'REF'].sample(3000, random_state=1)
    # There are none
    #sub2 = TNs[TNs['status'] == 'BAL'].sample(600, random_state=1)
    TNs_sub = pd.concat([sub0, sub1])
    TNs_sub[['chrom' ,'start', 'end']] = TNs_sub['region'].str.split(':|-', expand=True)
    TNs_sub = TNs_sub.reindex(columns=['chrom', 'start', 'end', 'GT', 'status', 'deltas'])

    TNs_sub.to_csv("MIMS.TrueNegative.TRRegions.tsv", sep='\t', index=False)
    return TNs
 
def make_TPs(data):
    # Make True Positive Regions
    # Filtering the sites to find those that are reasonable true-positives in the benchmark
    # This will create a per-locus baseline with an expected somatic VAF
    parts = []
    data['sample'] = data['sample'] + '_' + data['haplotype'].astype(str)
    for g, sub in data.groupby(['region', 'sub_region']):
        try:
            wide = sub.pivot(
                index=["chrom", "start", "end", "sub_region"],
                columns="sample",
                values="copies",
            )
        except ValueError:
            continue

        wide['is_single_motif'] = sub['motif'].nunique() == 1
        wide['is_variable'] = sub['copies'].nunique() != 1
        parts.append(wide)

    view = pd.concat(parts)
    view['non_na'] = view.notna().all(axis=1)
    view['pass_region'] = view[['is_single_motif', 'is_variable', 'non_na']].all(axis=1)

    # If there are non-square sub-regions, something complex is happening
    all_square = view.groupby(['chrom', 'start', 'end'])['non_na'].all()
    # If there are multiple is_variable sub_regions, somthing complex is happening
    one_variable = view.groupby(['chrom', 'start', 'end'])['is_variable'].sum() == 1

    # Subset to only the passing loci and annotate their motif
    x = view.reset_index(level=3).loc[list(set(all_square[all_square].index) & set(one_variable[one_variable].index))]
    benchmark = x[x['pass_region']]
    k = ['chrom', 'start', 'end', 'sub_region', 'motif']
    benchmark = benchmark.reset_index().set_index(k[:-1])
    benchmark['motif'] = data[k].sort_values(by=k).drop_duplicates(subset=k[:-1]).set_index(k[:-1])['motif']

    # Record the germline status
    benchmark['homozygous'] = benchmark['HG005_1'] == benchmark['HG005_2']

    samps = [_ for _ in benchmark.columns if _[0] == 'H']

    benchmark['max_cn_delta'] = benchmark[samps].max(axis=1) - benchmark[samps].min(axis=1)
    benchmark['has_variability'] = benchmark['max_cn_delta'] != 0
    benchmark['homopolymer'] = benchmark['motif'].str.len() == 1
    # Exclude homopolymers and site where there is less than 1 copy number change
    benchmark = benchmark[(benchmark['max_cn_delta'] >= 1) & ~benchmark['homopolymer']]

    # Annotate the somatic VAF
    # So all non HG005 samples copy number != HG005 copy number multiplied by prop

    props = {"HG00438": 0.5 / 100,
             "HG002":   2 / 100,
             "HG02257": 2 / 100,
             "HG02486": 2 / 100,
             "HG02622": 10 / 100,
             "HG005":   83.5 / 100}

    # For all non HG005, we want the hap VAF
    LV = [_ for _ in samps if not _.startswith('HG005')]
    HAP_VAF = np.array([props[_.split('_')[0]] / 2 for _ in LV])

    vafs = []
    for _, row in benchmark.iterrows():
        # The LowVaf Sample isn't equal to either germline copy number
        presence = (row[LV] != row['HG005_1']) & (row[LV] != row['HG005_2'])

        A = row[['HG005_1', 'HG005_2']].values
        B = row[LV].values
        # Get the delta relative to the closest germline length of each sample
        # Shape (len(B), len(A)): signed distance from each B[i] to each A[j]
        diffs = B[:, None] - A[None, :]

        # Index of closest A value for each B value
        closest_idx = np.argmin(np.abs(diffs), axis=1)

        # Signed closest difference (note: your example has 9 items, B has 10; last is 0.0)
        closest_diff = diffs[np.arange(len(B)), closest_idx]

        # At least a 10 bp difference to be considered somatic
        large_diff = (np.abs(closest_diff) * len(row['motif'])) >= MIN_DIFF
        filtered = closest_diff[large_diff]
        if len(filtered) != 0:
            summary = {
                "soma_max": np.max(filtered),
                "soma_min": np.min(filtered),
                "soma_median": np.median(filtered),
                "all_vaf": np.sum(presence * HAP_VAF),
                "soma_vaf": np.sum(large_diff * HAP_VAF),
            }
        else:
            summary = {
                "soma_max": np.nan,
                "soma_min": np.nan,
                "soma_median": np.nan,
                "all_vaf": np.sum(presence * HAP_VAF),
                "soma_vaf": np.sum(large_diff * HAP_VAF),
            }

        vafs.append(summary)

    x = pd.DataFrame(vafs)
    x.index = benchmark.index
    benchmark = pd.concat([benchmark, x], axis=1)

    # Now remove any that have vaf of zero, caused by all samples equaling one of the HG005 alleles (within MIN_DIFF)
    benchmark = benchmark[benchmark['soma_vaf'] != 0]

    # And also remove sites that are not homozygous in HG005 because the TR pipeline technically produces hVAF estimates
    # And since the HapMap artificial mix doesn't actually reflect haplotypes, we can't use them
    benchmark = benchmark[benchmark['homozygous']]

    # Formatting
    benchmark.drop(columns=['homozygous', 'is_variable', 'has_variability', 'homopolymer',
                     'pass_region', 'non_na', 'sub_region', 'is_single_motif', 'max_cn_delta'], inplace=True)
    benchmark = (
        benchmark.reindex(columns=['chrom', 'start', 'end', 'motif', 'soma_vaf', 'soma_min',
                            'soma_median', 'soma_max', 'all_vaf', 'ref_0', 'HG005_1', 'HG005_2',
                            'HG002_1', 'HG002_2', 'HG00438_1', 'HG00438_2',  'HG02257_1',
                            'HG02257_2', 'HG02486_1', 'HG02486_2', 'HG02622_1', 'HG02622_2'])
        .rename(columns={'ref_0': 'ref'})
        .sort_values(by=['chrom', 'start', 'end'])
        .round({_:2 for _ in tp.columns if _.startswith('HG') or _.startswith('soma_m') or _ == 'ref'})
    )


    benchmark.to_csv("MIMS.TruePositive.TRRegions.tsv", sep='\t')

if __name__ == '__main__':
    reference = "/Users/English/code/references/grch38/GRCh38_1kg_mainchrs.fa"
    regions = parse_regions("/Users/English/code/SMaHT_MIMS/tr_bench/bench_regions.bed")
    # Take the original alignments
    vcf = "smaht.single.nophab.vcf.gz"


    vcf2hap = VCFtoHaplotypes(reference, [vcf])
    vcf2hap.set_regions(regions, buff=0)
    # For re-running, switch comments below
    haps = vcf2hap.build_all()
    joblib.dump(haps, 'haps.jl')
    #haps = joblib.load('haps.jl')

    TNs = make_TNs(haps)
    to_drop = set(TNs['region'])
    
    # Process the regions
    # Drop trivial regions here, so they're never sent to a worker
    tasks = [
        (region, seq_dict)
        for region, seq_dict in haps.items()
        if region not in to_drop and should_check(seq_dict)
        ]#[:100]

    print("Checking", len(tasks), "regions")
    
    results = thread_map(
        partial(process_region, m_name='unk'),
        tasks,
        max_workers=N_WORKERS,
        #chunksize=max(1, len(tasks) // (N_WORKERS * 20)),
    )
    data = pd.DataFrame([row for rows in results for row in rows])
    # Drop this to skip, but load
    data.to_csv("MIMS.TR.bench_loci.tsv.gz", sep='\t', index=False)
    
    # Select TPs
    make_TPs(data)


