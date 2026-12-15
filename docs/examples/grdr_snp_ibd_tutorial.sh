#!/usr/bin/env bash
# Self-contained end-to-end Joint SNP + Residual IBD GRDR tutorial.
# Compare the typed SNP coefficient and residual IBD coefficient from the same
# simulation using exact snp-fit and randomized snp-rhe.
set -euo pipefail
umask 077

WORKDIR="${1:-grdr_snp_ibd_demo}"
# Create a fresh, private directory. An existing path could hold study data.
if ! mkdir -m 700 -- "$WORKDIR"; then
    printf 'Choose a new directory under an existing parent. No files written in %s.\n' "$WORKDIR" >&2
    exit 1
fi
cd -- "$WORKDIR"

command -v snipar-rdr >/dev/null || { echo "Install SNIPar first" >&2; exit 1; }

# 1. Generate a mixed-family pedigree, phased IBD tracts, and a phased VCF where
#    measured and withheld variants have the same expected sum of squared
#    standardized effects. Withheld frequencies are 2% to 10%.
python - <<'PY'
import csv, itertools
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

rng = np.random.default_rng(91407)
blocks = 10
n_clans = 36

ped, geno, origin_cm, origin_bp, phen_ids, age_map, seg = [], [], [], [], [], {}, []
for clan in range(n_clans):
    genos = {}
    for f, (n_kids, n_typed_par) in enumerate(((2, 0), (1, 1), (1, 2), (2, 1), (2, 2))):
        fam = f"c{clan}f{f}"
        parents = [fam + "m", fam + "p"]
        kids = [f"{fam}k{i}" for i in range(n_kids)]
        first = np.stack([rng.integers(2, size=blocks), rng.integers(2, size=blocks) + 2])
        second = np.stack([np.repeat(4 + 2 * f, blocks), np.repeat(5 + 2 * f, blocks)])
        adults = [first, second]
        known = [] if n_typed_par == 0 else ([clan % 2] if n_typed_par == 1 else [0, 1])
        for k in known:
            geno.append(parents[k])
        for k in (0, 1):
            genos[parents[k]] = adults[k]
        for kid in kids:
            geno.append(kid)
            ped.append([fam, kid, parents[0], parents[1], f"block_{clan}"])
            phen_ids.append(kid)
            age_map[kid] = rng.normal()
            t = np.stack([a[rng.integers(2, size=blocks), np.arange(blocks)] for a in adults])
            switch = rng.integers(2, size=blocks)
            genos[kid] = np.take_along_axis(t, np.stack([switch, 1 - switch]), axis=0)
            if n_typed_par == 1:
                for b in range(blocks):
                    hap = int(switch[b] != known[0])
                    origin_cm.append([kid, parents[known[0]], "1", b, b + 1, hap])
                    origin_bp.append([kid, parents[known[0]], "1", b * 1000, (b + 1) * 1000, hap])
    for (i, u), (j, v) in itertools.combinations(genos.items(), 2):
        for a, b in itertools.product(range(2), repeat=2):
            for k in np.flatnonzero(u[a] == v[b]):
                seg.append([i, a, j, b, "1", k, k + 1])

# Drop alleles onto founder IBD equivalence classes: 12 typed SNPs + 12 withheld causal variants per block
offset = {gid: 2 * idx for idx, gid in enumerate(geno)}
ends = [[] for _ in range(blocks)]
for i1, h1, i2, h2, _, lo, hi in seg:
    if i1 not in offset or i2 not in offset:
        continue
    for b in range(blocks):
        if lo <= b + 0.5 < hi:
            ends[b].append((offset[i1] + h1, offset[i2] + h2))

typed_dosage = np.zeros((len(geno), blocks * 12))
withheld_dosage = np.zeros((len(geno), blocks * 12))
with Path("chip.vcf").open("w") as vcf:
    vcf.write("##fileformat=VCFv4.2\n")
    vcf.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    vcf.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *geno]) + "\n")
    t_col = w_col = 0
    for b, pairs in enumerate(ends):
        graph = sparse.csr_matrix((np.ones(len(pairs)), np.asarray(pairs).T), shape=(2 * len(geno), 2 * len(geno)))
        n_comp, labels = connected_components(graph, directed=False)
        for j in range(12):
            af = rng.uniform(0.20, 0.48)
            alleles = rng.binomial(1, af, n_comp)[labels].reshape(-1, 2)
            typed_dosage[:, t_col] = (alleles.sum(axis=1) - 2 * af) / np.sqrt(2 * af * (1 - af))
            t_col += 1
            pos = b * 1000 + 10 + j * 10
            calls = [f"{a0}|{a1}" for a0, a1 in alleles]
            vcf.write("\t".join(["1", str(pos), f"snp_{pos}", "A", "G", ".", "PASS", ".", "GT", *calls]) + "\n")
            # Untyped causal variant on the same IBD haplotype structure
            af_w = rng.uniform(0.02, 0.10)
            w_all = rng.binomial(1, af_w, n_comp)[labels].reshape(-1, 2)
            withheld_dosage[:, w_col] = (w_all.sum(axis=1) - 2 * af_w) / np.sqrt(2 * af_w * (1 - af_w))
            w_col += 1

beta_typed = rng.normal(0.0, np.sqrt(0.30 / typed_dosage.shape[1]), size=typed_dosage.shape[1])
beta_withheld = rng.normal(0.0, np.sqrt(0.30 / withheld_dosage.shape[1]), size=withheld_dosage.shape[1])
g_val = typed_dosage @ beta_typed + withheld_dosage @ beta_withheld
idx_map = {gid: idx for idx, gid in enumerate(geno)}
phen = [[kid, f"{0.2 * age_map[kid] + g_val[idx_map[kid]] + rng.normal(0.0, np.sqrt(0.40)):.6f}",
         f"{age_map[kid]:.6f}"] for kid in phen_ids]

def write_tsv(name, header, rows):
    with Path(name).open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)

write_tsv("pedigree.tsv", "family_id child_id mother_id father_id block_id", ped)
write_tsv("genotyped.tsv", "id", ((g,) for g in geno))
write_tsv("phenotypes.tsv", "id y age", phen)
write_tsv("segments.tsv", "id1 hap1 id2 hap2 chrom start_cm end_cm", seg)
write_tsv("origins_cm.tsv", "child_id parent_id chrom start_cm end_cm hap", origin_cm)
write_tsv("origins_bp.tsv", "child_id parent_id chrom start_bp end_bp hap", origin_bp)
write_tsv("hbd.tsv", "id chrom start_cm end_cm", [])
write_tsv("mask.tsv", "chrom start_cm end_cm", [["1", 0, blocks]])
PY

# 2. Build IBD segregation cache and diploid IBD GRM
snipar-rdr design --pedigree pedigree.tsv --genotyped genotyped.tsv \
  --segments segments.tsv --hbd hbd.tsv --origins origins_cm.tsv \
  --mask mask.tsv --out design.sqlite

snipar-rdr reml-grm --genotyped genotyped.tsv --segments segments.tsv \
  --mask mask.tsv --hbd hbd.tsv --out diploid.npz

# 3. Build family-centered SNP matrices and fit Joint SNP + Residual IBD model
snipar-rdr snp-grm --vcf chip.vcf --pedigree pedigree.tsv \
  --origins origins_bp.tsv --out array_matrices

snipar-rdr snp-fit --matrices array_matrices --common-bins common \
  --design design.sqlite --grm diploid.npz \
  --phenotypes phenotypes.tsv --pheno y --covariates age \
  --also-snp-only --out joint_fit

# 4. Run matrix-free randomized marker estimator (snp-rhe) directly on chip.vcf + IBD design
snipar-rdr snp-rhe --vcf chip.vcf --pedigree pedigree.tsv \
  --origins origins_bp.tsv --common-bins common \
  --design design.sqlite --grm diploid.npz \
  --phenotypes phenotypes.tsv --pheno y --covariates age \
  --also-snp-only --out rhe_fit

# 5. Repeat the randomized fit using the matrices from step 3
snipar-rdr snp-rhe --matrices array_matrices --common-bins common \
  --design design.sqlite --grm diploid.npz \
  --phenotypes phenotypes.tsv --pheno y --covariates age \
  --also-snp-only --out rhe_saved

python - <<'PY'
import csv
from math import isclose
from pathlib import Path

with Path("joint_fit.fitted_components.tsv").open() as fh:
    exact = {r["parameter"]: r for r in csv.DictReader(fh, delimiter="\t")}
with (Path("rhe_fit") / "fitted_components.tsv").open() as fh:
    rhe = {r["parameter"]: r for r in csv.DictReader(fh, delimiter="\t")}
with (Path("rhe_saved") / "fitted_components.tsv").open() as fh:
    saved = {r["parameter"]: r for r in csv.DictReader(fh, delimiter="\t")}
for key, row in rhe.items():
    for field in ("h2", "fitted_se"):
        if not isclose(float(row[field]), float(saved[key][field]), rel_tol=2e-5, abs_tol=2e-6):
            raise ValueError(f"Stored and streamed fits differ for {key} {field}")
print("Parameter        Exact snp-fit (SE)     Streamed snp-rhe (SE)")
for key in ("snp_only", "common_snp", "residual_ibd", "total"):
    e, r = exact[key], rhe[key]
    print(f"{key:14s}   {float(e['h2']):7.3f} ({float(e['fitted_se']):.3f})      "
          f"{float(r['h2']):7.3f} ({float(r['fitted_se']):.3f})")
PY
