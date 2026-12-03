#!/usr/bin/env bash
# Run inside the extracted family_ld_example directory.
set -eu

# SCORE
mkdir -p results
family_ld.py score --vcf chr20.vcf --pedigree pedigree.txt \
  --probes 64 --seed 1 --out results/chr20.npz
# END SCORE

# H2
family_ld.py h2 --cache results/chr20.npz --sumstats trait1.sumstats.hdf5 \
  --phenotype-variances 0.89386712 --out results/h2.json
# END H2

# RG
family_ld.py rg --cache results/chr20.npz \
  --trait1 trait1.sumstats.hdf5 --trait2 trait2.sumstats.gz \
  --phenotype-variances 0.89386712 0.91161592 --out results/rg.json
# END RG

# INSPECT
python - <<'PY'
import json

with open("results/rg.json") as handle:
    result = json.load(handle)
print(result["n_test"], "test SNPs,", result["n_blocks"], "jackknife blocks")
for name in ("seg_variance1", "seg_variance2", "seg_covariance", "seg_h2_1", "rg"):
    metric = result["metrics"][name]
    print(name, metric["estimate"], metric["se"])
PY
# END INSPECT

# POOLED
family_ld.py h2 --vcf chr20.vcf --king relationships.kin0 --agesex agesex.txt \
  --reference-mode pooled --sumstats trait1.sumstats.hdf5 \
  --probes 64 --seed 1 --phenotype-variances 0.89386712 \
  --write-cache results/pooled20.npz --out results/pooled_h2.json
# END POOLED

# META
for site in cohort_a cohort_b; do
  family_ld.py score --vcf chr20.vcf --pedigree pedigree.txt \
    --keep "$site/probands.txt" --scale-file common_scales.tsv \
    --save-projections --probes 64 --seed 31 --out "$site/ref20.npz"
done
family_ld.py meta --manifest cohorts.json --out results/meta.json
# END META
