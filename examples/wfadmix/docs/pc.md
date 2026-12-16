# Project PCs with robust family scores

A projected PC is a weighted sum of allele counts. With `pgs.py --robust`, score all selected PCs together. SNIPar shares genotype reads across the PCs and infers parental origin once per chromosome. Pass the resulting files together to GRDR so it can estimate the within-family effects of all selected PCs on the same offspring. You can reuse the scores across quantitative traits.

## Score two PCs

Run from `examples/wfadmix` after installing SNIPar. Use a fresh output directory. The synthetic data include two chromosomes and 48 families.

```sh
python run.py workbench demo --out toy
pgs.py toy/axes --robust --pedigree toy/pedigree.txt \
    --vcf toy/prepared/phased.vcf --vcf-pass-only --no-quality-filter \
    --map 'examples/pc/map_@.txt' \
    --weights examples/pc/PC1.weights.txt --weights examples/pc/PC3.weights.txt
```

The outputs are `toy/axes.PC1.pgs.txt` and `toy/axes.PC3.pgs.txt`. Each file records coverage for its own nonzero weights. A marker with no weight on PC1 can contribute to PC3 and inform which parental copy was transmitted.

The toy VCF has already passed quality filters. Apply your study filters to real data. The map has columns `pposition` (bp) and `gposition` (cM). For the [KING alternative](native.md), replace the pedigree argument with `--king toy/king.kin0 --agesex toy/agesex.txt`. Use phased genotypes to measure an observed parent's transmission in a singleton duo.

## Fit GRDR

The toy example ends at the scoring step. For a study with a [prepared IBD design](../../../docs/rdr.rst), use the study pedigree, genotypes and a quantitative phenotype that retains variation along the selected axes. If the weights are in one table with columns `SNP A1 A2 A1_FREQ PC1 PC3`, select both columns together.

```sh
pgs.py study --robust --pedigree pedigree.txt --vcf phased.vcf.gz \
    --weights loadings.txt --beta_col PC1 PC3
```

For [PLINK 2 allele loadings](../../../docs/pgs.rst#project-pcs-for-grdr), replace
`--weights loadings.txt` with `--weights ref.eigenvec.allele --plink-freq ref.afreq`.
Use the allele frequencies from the independent sample in which you computed the PCs.
SNIPar converts the loadings and scores the selected axes in one pass.

Pass the complete score files to GRDR to estimate the slopes jointly. Adding `--phenofile` to `pgs.py` fits a separate model for each score.
For the optional [variance of predicted group means](../../../docs/rdr.rst#how-much-variation-lies-between-group-means),
add `--ancestry-groups groups.tsv` to the GRDR command below. The table needs
`id` and `group` columns. Labels leave the continuous prediction and heritability fit unchanged.

```sh
snipar-rdr joint12 --design design.sqlite --phenotypes traits.tsv \
    --trait height --covariates age sex \
    --pc-scores study.PC1.pgs.txt study.PC3.pgs.txt --out height.pc
```

Distinct filenames name the axes. GRDR matches by child IID and checks the family records. For each PC, GRDR uses the child's score minus the midparent score for a trio. In a duo, it uses the observed parent's transmitted score minus half that parent's diploid score. For siblings without measured parental transmissions, it subtracts the mean score of the measured siblings, including the focal child. No separate phenotype fit or manual centering is needed.

PCs are signed. Keep each selected axis. For local ancestry instead, use `pgs.py --transmission score` and supply its table to `--ancestry-proportions` in a separate run with one reference source. See the [ancestry workflow](native.md).

## Convert loadings to PGS weights

The [example weights](../examples/pc/PC1.weights.txt) have columns `SNP b A1 A2 A1_FREQ`. Match the SNP IDs, genome build, alleles and strand to the genotypes. Use the frequency p of the counted allele A1 in the independent training sample, with 0 < p < 1. The optional `A1_FREQ` column is recommended.

If the PCA program gives per-allele coefficients, use those as b or put the coefficients in separate columns named for the axes. In a single table, both coefficients on a row refer to the same A1. For right singular vector entries v from standardized genotypes, divide each entry by the marker SD and keep the training normalization. The [example script](../scripts/pc_example.py) uses 60 independent reference individuals and a factor of 1/√M for M = 200 markers. For each marker, g counts A1 copies and h indicates transmission of A1.

```text
b = v / sqrt(M × 2p(1 − p))
diploid score     P = sum b(g − 2p)
transmitted score T = sum b(h − p)
```

Run `python scripts/pc_example.py` to regenerate both weight files from the [synthetic panel](../examples/workbench/reference.vcf). The example reverses the counted allele on alternate rows, reversing the sign and replacing p by 1 − p.

GRDR uses the `shared_` score columns. Without `A1_FREQ` these use the scoring probands' allele frequencies. A common centering shift cancels in T − P/2, but the shift in the child's score can vary across families with different sets of callable markers. The shared scores retain their original units even with `--scale_pgs`.

## Check missing genotypes

A marker with a missing required genotype or unresolved transmission drops out of all shared scores for that family. This prevents a difference caused by scoring a parent and child on different markers. Keep all nonzero weights in the input, including absent variants and allele mismatches, so that the coverage denominator stays fixed.

GRDR requires both fractions below to reach `--min-pc-coverage` (default 0.98) for each measured offspring and each PC.

* `shared_n / shared_total` is the fraction of nonzero markers retained.
* `shared_mass` is the retained fraction of the sum of b² × 2p(1 − p) with training frequencies (`shared_metric=loading`) or b² otherwise (`shared_metric=weight`).

If either check fails, the fit stops. Check IDs, alleles, missingness and phase before rescoring. Use `--keep` to define a consistent study roster if needed. Inspect `ancestry.pc_coverage` in the QC JSON. Legacy robust files without the extra fields produce a warning because the retained markers cannot be verified. If you set `--min-pc-coverage` explicitly, all files must have verifiable coverage. GRDR also accepts one existing table of PCs by IID or one previously generated WFAdmix PC score table.

## Verify the projections

```sh
python run.py compare-pgs --out runs/check
```

Inspect `runs/check/comparison.json`. The independent calculation uses known transmissions. Across 88 offspring and 60 parental transmissions the maximum absolute discrepancy on either PC was below 5 × 10⁻¹⁶. The [missing-genotype test](../../../tests/test_wfadmix_pc.py) masks one genotype each in a sibling, a mother and a child with one typed parent at three distinct sites. Seven children retained 199 of 200 markers. Both PCs passed the default coverage check and failed a requirement of complete coverage.

## How closely do the PCs track local ancestry?

The archived results below compare PC projections with known ancestry in this synthetic sample. The parent and offspring regressions are separate simulation checks. The scoring command above writes the scores only.

| Result from the synthetic example | [PC1](../results/pc/PC1.json) | [PC3](../results/pc/PC3.json) |
| --- | ---: | ---: |
| Pearson correlation with child A fraction, 88 children | 0.994 | 0.025 |
| Correlation between transmitted scores and transmitted A contributions, 40 first-parent records | 0.995 | −0.181 |
| Correlation after subtracting half the observed parent score on each scale | 0.976 | −0.357 |
| Child outcome slope per raw diploid PC unit (cluster SE), 48 families | 4.235 (1.295) | 1.562 (7.754) |
| Parent outcome slope on transmitted PC per parental SD (cluster SE), 32 families | 0.248 (0.822) | −0.065 (1.136) |
| Transmitted-on-full-parent slope, 60 pairs | 0.518 | 0.570 |

Both axes used 200 of 200 markers. All 48 families passed. The synthetic founders have a strong two-source frequency separation, so PC1 tracks A even in the transmission residual. PC3 has little genome-wide agreement. The transmission correlations use repeated family observations and are descriptive. Marker weights differ from the base-pair weighting of ancestry. Numerical slopes cannot be compared without specifying the units of the contrast.
