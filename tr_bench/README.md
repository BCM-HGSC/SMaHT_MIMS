# README
# Workflow

1. Intersect adotto TR catalog to the MIMS evaluatable regions
    adotto must be fully inside and I want to keep the adotto boundaries
```
# Adotto regions that are evaluatable over MIMS
bedtools intersect -f 1 -a ~/code/Adotto/adotto.v2.1.bed -b ../benchmark_v2/smaht_mims_sv_v2_hard_regions.bed > tmp.bed
# And subtract segdup regions out of caution
bedtools intersect -v -a tmp.bed -b grch38.segdup.bed.gz > bench_regions.bed
# Bed file from ucsc table browser
```

2. Make the benchmark files:
Note: has hard coded paths to the vcf/reference/bed
```
python make_tr_benchmark.py
```


# Description

We used the HapMap Mix from SMaHT to create a tandem repeats benchmark

