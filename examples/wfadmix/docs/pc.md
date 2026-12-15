# Projected PCs and transmissions

The same loading vector, reference frequencies and allele convention can score a parent's two copies and the single copy inherited by a child. A PC is a signed linear projection. Its magnitude depends on the training panel and normalization. A local ancestry fraction measures genome coverage assigned to a source. A high correlation in one pedigree panel does not establish a universal conversion.

## Use the installed package

Start with the [native SNIPar inputs](native.md) for a pedigree or KING and ages/sex. The optional comparison below runs ordinary `pgs.py --robust` on the same genotypes and writes a separate report. The following archived comparison also exercises the internal roster for unknown roles. The historical checkout below is only for replaying that original benchmark.

## Reproduce the synthetic comparison

From the examples/wfadmix directory, use the shipped [synthetic reference](../examples/workbench/reference.vcf) and [prepared family inputs](../examples/workbench/prepared/). The first command regenerates the checked-in [PC1 and PC3 loading panel](../examples/pc/loadings.tsv) and example maps. It fits a single SVD over both chromosomes using the 60 external synthetic panel individuals, with no probands, parents or phenotypes in the fit. PC1 points toward panel A and the largest absolute PC3 loading is positive in ALT coding. The script reverses the counted allele, frequency and loading sign on alternate rows to test harmonization. SVD rounding can change the last digits across platforms.

```sh
python scripts/pc_example.py
prep=examples/workbench/prepared
pgs.py --transmission score --families "$prep/families.tsv" --vcf "$prep/phased.vcf" \
  --map "$prep/map.tsv" --calls examples/workbench/truth.tsv --sources A B --out runs/truth

for pc in PC1 PC3
do
  pgs.py --transmission pc --families "$prep/families.tsv" --vcf "$prep/phased.vcf" \
    --loadings examples/pc/loadings.tsv --pc "$pc" --orientation runs/truth/orientation.tsv \
    --ancestry runs/truth/scores.tsv --source A --parent-phenotypes examples/pc/parent_phenotypes.tsv \
    --out "runs/$pc"
done
```

The input ancestry calls in this comparison are simulated truth. The orientation step estimates which VCF copy came from parent 1 using **genotypes**. For an oracle check substitute `examples/workbench/truth_origins.tsv` for the orientation file. To measure empirical agreement with inferred tracts, supply the corresponding LAI-based scores to `--ancestry`. Recheck family, marker and orientation coverage first.

For a **PC-only analysis**, omit `--ancestry` and replace `--orientation runs/truth/orientation.tsv` with `--map "$prep/map.tsv"`. This uses the same phased genotype anchors and switch model, with no LAI data required. Use `--min-posterior` (default 0.9) to threshold this caller. With `--map`, the optional [joint family posterior input](joint.md) can supply independent estimates from the sibling likelihood for covered sites.

| Result from the synthetic example | [PC1](../results/pc/PC1.json) | [PC3](../results/pc/PC3.json) |
| --- | ---: | ---: |
| Pearson correlation with child A fraction, 88 children | 0.994 | 0.025 |
| Correlation between transmitted scores and transmitted A contributions, 40 first-parent records | 0.995 | −0.181 |
| Correlation after subtracting half the observed parent score on each scale | 0.976 | −0.357 |
| Child outcome slope per raw diploid PC unit (cluster SE), 48 families | 4.235 (1.295) | 1.562 (7.754) |
| Parent outcome slope on transmitted PC per parental SD (cluster SE), 32 families | 0.248 (0.822) | −0.065 (1.136) |
| Transmitted-on-full-parent slope, 60 pairs | 0.518 | 0.570 |

Both axes used 200 of 200 markers. All 48 families passed. The synthetic founders have a strong two-source frequency separation, so PC1 tracks A even in the transmission residual. PC3 has little genome-wide agreement. The transmission correlations use repeated family observations and are descriptive. Marker weights differ from the base-pair weighting of ancestry. Numerical slopes cannot be compared without specifying the units of the contrast.

## Inputs, allele alignment and scale

Use a single QCed phased autosomal VCF for all family members and all scores. Supply one biallelic PASS record per unique coordinate with a unique ID (or `.` for a coordinate-based fallback), in numeric chromosome and position order. Use identical reference build, normalized REF and ALT alleles and strand in the loading table. The orientation TSV uses `chrom pos child parent1 hap`, where 1 or 2 selects the inherited VCF copy, and 0 indicates an unresolved label. The caller already thresholds the posterior. Missing orientations cannot resolve a heterozygous child's transmission. The observed parental ID suffices for scoring when paternal and maternal roles are unknown.

The tab-separated loading columns are `chrom pos ref alt a1 p PC1 PC3`. Only the requested PC column is required. The input must contain **all** M original reference variants, including unavailable sites. Use the counted allele `a1`, its training frequency p, and the unscaled right singular vector entry V for that allele. Identify the upstream file format before converting. An already-scaled weight would otherwise be normalized twice. Let g count a1 copies in a diploid individual and h indicate one transmitted copy. For included markers j the calculation is

```text
w_j = V_j / sqrt(M × 2 p_j (1 − p_j))
P   = sum_j w_j (g_j − 2 p_j)
T   = sum_j w_j (h_j − p_j)
```

A centered pseudo-diploid score on 2h must be divided by two. Each offspring's paternal and maternal T scores sum to its P. Under random transmission E[T | parent] = P_parent / 2. Thus a duo's contrast uses T − P_parent / 2. For a trio the contrast is P_child − (P_parent1 + P_parent2) / 2. Siblings use deviations from the family mean. The child fits in `pc.json` use the same [observed-family machinery](../../../snipar/wfadmix/estimate.py) as the ancestry workflow. To refit with prespecified covariates present in the family table use `pgs.py --transmission fit --scores runs/PC1/scores.tsv --axes PC1 --covariates age --out runs/PC1/adjusted.json`. Omit a compositional baseline for a PC.

The scorer excludes allele mismatches, filtered sites, zero weights and absent variants, and records the reason in `variants.tsv`. Within a nuclear family it uses one common marker mask across parents, children and transmissions. Genotype missingness, an unresolved heterozygote or an incompatible parental allele removes the site for that family, including optional trio transmissions. Homozygous child genotypes have an unambiguous allele. The strict shared mask can reduce trio coverage. The default `--min-coverage .98` requires 98% of nonzero panel sites and 98% of their squared loading mass. This is an illustrative threshold. Inspect `coverage.tsv` and vary it, including a complete-mask analysis. The original M remains fixed. Missing sites contribute zero to the centered sum and no missing parental score is reconstructed. Unequal masks across families and nonrandom errors can still alter the slope.

## Check agreement with ordinary PGS scoring

After projecting the PCs above, run the comparison from `examples/wfadmix`.

```sh
for pc in PC1 PC3
do
  python run.py compare-pgs --projection "runs/$pc" \
    --vcf examples/workbench/prepared/phased.vcf --map 'examples/pc/map_@.txt' \
    --out "runs/check-$pc"
done
```

Inspect `comparison.json` in each output directory for the child, parent and transmitted-copy comparisons. The command reads the original PC projection, family coverage, pedigree and weights. It leaves the input files unchanged. The comparison uses the ordinary PGS map format with columns `pposition` and `gposition`.

### Replay the archived benchmark

The checked-in JSONs include an actual run of [snipar development/audit-performance, e2afa3c65e486503a97da92f01e18a90862a8e43](https://github.com/AlexTISYoung/snipar/tree/e2afa3c65e486503a97da92f01e18a90862a8e43) retrieved 13 December 2026. Its [branch guide](https://github.com/AlexTISYoung/snipar/blob/e2afa3c65e486503a97da92f01e18a90862a8e43/docs/pgs.rst) and [setup metadata](https://github.com/AlexTISYoung/snipar/blob/e2afa3c65e486503a97da92f01e18a90862a8e43/setup.py) define the interface for this comparison. The [published guide](https://snipar.readthedocs.io/en/latest/guide.html) covers an earlier software environment. In an isolated environment with Python 3.12, Git, a C++ compiler and OpenMP installed, run the following from the examples/wfadmix directory.

```sh
git clone https://github.com/AlexTISYoung/snipar.git runs/snipar-src
git -C runs/snipar-src checkout --detach e2afa3c65e486503a97da92f01e18a90862a8e43
(cd runs/snipar-src && python setup.py build_ext --inplace)
```

Append `--checkout runs/snipar-src` to each `python run.py compare-pgs` invocation above. The optional path checks the Git revision and tracked source changes, then runs [pgs.py](https://github.com/AlexTISYoung/snipar/blob/e2afa3c65e486503a97da92f01e18a90862a8e43/snipar/scripts/pgs.py) from the checkout. For the checked run, Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1 were used. The native decoder was reused from an installed snipar environment after verifying byte-identical Cython source and declarations against that commit. The synthetic maps are in bp and cM. On real data supply validated build-specific `pposition gposition` maps with one file per chromosome and the same indexing.

The adapter writes a positional `pedigree.txt` and a `weights.txt` containing `SNP b A1 A2`. It invokes robust observed-only scoring with the phased VCF, prefiltered calls, and the map. The snipar pedigree omits offspring whose observed parents have unresolved maternal or paternal roles. The independent method runs [duoHMM across biallelic markers](https://github.com/AlexTISYoung/snipar/blob/e2afa3c65e486503a97da92f01e18a90862a8e43/snipar/imputation/duo_transmit.py), including unweighted phase evidence. It writes `snipar.pgs.txt`. The parent and child phenotype fits in this repository use the common-mask WFAdmix projections. The optional snipar run tests the projection and transmission steps.

[snipar centers on the scoring probands](https://github.com/AlexTISYoung/snipar/blob/e2afa3c65e486503a97da92f01e18a90862a8e43/snipar/pgs_family_scores.py). Add the sum of w times (mean proband g − 2p) to each diploid output, and half this shift to each haploid output, to compare with reference-centered projections. The comparator restricts to complete WFAdmix masks and records sample counts and errors. In the synthetic run, maximum absolute differences were below 5 × 10⁻¹⁶ for each PC across 80 children, 48 parent rows and 48 transmitted haplotypes with observed parental roles. [Unresolved snipar calls](https://github.com/AlexTISYoung/snipar/blob/e2afa3c65e486503a97da92f01e18a90862a8e43/snipar/pgs_origin.py) can be omitted from the haplotype alone, in which case the common shift cannot restore the missing contribution. Investigate any discrepancy before interpreting results.

## Controlled Tier handoff and separate parent outcome

Use the [Workbench procedure](workbench.md) and [All of Us quality report](https://support.researchallofus.org/hc/en-us/articles/50655639562900-All-of-Us-Genomics-Multi-omics-Quality-Report) inside the approved environment. Record the release, build, object generation, training samples, PC index and sign, normalization, allele coding, reference frequencies, loading file checksum, sample/variant filters and map in the run manifest. Retain the union of usable loading sites and phase markers during extraction. Re-evaluate all scores on the same phased WGS callset. Do not infer a missing loading from a study frequency. Verify the denominator M in the release-specific notebook against a held-out calibration set.

Supply `--released` with an `id PC1 PC3` TSV to measure matching parent counts, correlations and absolute errors against released projections. Also inspect transmission regression slopes and trio sum errors in `pc.json`. A correct sum alone cannot detect a swap of the two parental labels.

For the parent-outcome model, pass a unique `parent y` TSV to `--parent-phenotypes`. The separate model is

```text
Y_parent = intercept + b_T × T_parent→child / s + b_P × P_parent / s + error
```

Fit PC1 and PC3 one at a time. Here s is the population-form SD of P across distinct included parents. Each parent receives equal total weight split across children. The sandwich SE clusters by disjoint family. Report b_T conditional on the full parental score. A pre-existing parental trait may serve as a negative control under random transmission and no child-to-parent influence. Selection, shared measurement error and child-to-parent effects can change this association. Its outcome and interpretation differ from the child regression. Keep individual-level files inside the Controlled Tier. The only reports checked in here describe synthetic data.
