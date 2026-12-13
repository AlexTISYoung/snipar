# Use the native robust PGS estimator for two ancestry sources

**A separate estimator is optional for a two-source contrast with known roles for observed parents.** Integrate the local ancestry calls and orient the transmissions with `snipar-admix score`. Use `pgs-export` to convert its child-level table into precomputed family scores. The existing `pgs.py --robust` then fits the direct effect, including optional sparse relatedness. A call table alone lacks the pedigree, transmission direction, masks and integrated fractions needed for this regression.

For three or more sources, use [fit](estimator.md) or [grm](grm.md) with K−1 simultaneous predictors. The native direct-effect interface accepts one score per person. Repeating that regression separately for each source lets the mixture of all other sources change with it. Such slopes generally differ from increasing one component while holding the other K−2 fixed and decreasing a particular baseline. The exporter rejects extra source components, including all-zero columns. With one source there is no contrast. Single-source **individuals** are valid in a two-source cohort. Families with no segregation provide no raw within-family variation.

### A three-source counterexample

Take three sibling pairs with outcome differences ΔY = 10 ΔA + 4 ΔB. C is the omitted component. The sibling fractions equal their pair mean plus or minus half the listed difference.

| Pair mean (A, B, C) | ΔA | ΔB | ΔC | ΔY |
| --- | ---: | ---: | ---: | ---: |
| (0.35, 0.35, 0.30) | 0.2 | 0 | −0.2 | 2.0 |
| (0.50, 0.25, 0.25) | 0 | 0.2 | −0.2 | 0.8 |
| (0.25, 0.40, 0.35) | 0.2 | −0.2 | 0 | 1.2 |

The joint within-pair regression recovers **10 for A replacing C** and **4 for B replacing C**. A alone gives ΣΔAΔY / ΣΔA² = (0.4 + 0.24) / 0.08 = **8** because the last pair trades A against B. The B-only and C-only slopes are **−1** and **−7**. Even subtracting the C-only slope gives 15 and 6. As a check, three manually constructed single-score tables run through the native sibling design gave 8, −1 and −7. This noiseless example illustrates the choice of estimand only.

## Reproduce the native fit

Run from the installed development branch's `examples/wfadmix` directory using a fresh output path. The native step requires SNIPar with the robust family-score interface. The first command scores the packaged synthetic FLARE calls and synthetic truth, so this example needs no FLARE installation.

```sh
umask 077
bash scripts/demo.sh runs/pgs-input
d=runs/pgs-flare
snipar-admix pgs-export --scores runs/pgs-input/flare/scores.tsv \
    --axis A --baseline B --out "$d"
pgs.py "$d/native" --robust --pgs "$d/scores.pgs.txt" \
    --phenofile "$d/phenotype.txt"
cat "$d/native.robust.designs.txt"
grep '^robust.direct' "$d/native.effects.txt"
snipar-admix fit --scores "$d/matched.tsv" --axes A --baseline B \
    --out "$d/matched-ols.json"
python scripts/pgs_bridge_compare.py --export "$d" --out "$d/comparison.json"
```

For the synthetic reference-free example, first run `bash scripts/workbench_pipeline.sh demo runs/pgs-learn-input`. Repeat the export and native steps with `d=runs/pgs-learn`, `--scores runs/pgs-learn-input/scores.tsv`, `--axis C1` and `--baseline C2`. Use `--axes C1 --baseline C2` in the matched OLS fit. Verify that exactly two components were selected and check the component direction in every run. The learned components are unlabeled.

* If numeric covariates are present in the input score table, pass e.g. `--covariates age male` to the export and matched fit. Add `--covar "$d/covariates.txt"` to the native command.
* For an available [sparse relatedness file](grm.md), add `--grm relatives.seg --sparse_thresh .05` to the native command. Use `--grm relatives.seg --sparse-thresh .05` with the comparison script to also run matched joint sparse GLS. Supply the same file and cutoff.
* Use the generated phenotype and covariates without dropping more rows. Omit `--scale_pgs` and `--scale_phen`. Both **slope and SE are in original outcome units per 1.0 replacement** of the baseline by the selected component. Read `robust.direct`. The parental coefficients labeled NTC are nuisance terms here and do not establish a causal parent effect.
* `audit.json` gives mutually exclusive exclusion counts, subjects and families retained, axis, baseline and covariates. `matched.tsv` retains the original rows passed to the native fit. Protect all individual-level inputs and outputs. Only the example aggregate summaries are archived.

## Export rules

| Native column | Quantity on the selected axis |
| --- | --- |
| FID, IID | Nuclear family and child identifiers |
| FATHER_ID, MOTHER_ID | Observed parents by role, literal `NA` if absent |
| proband | Child diploid ancestry fraction X |
| sibship | Mean X over retained siblings including self, for groups of at least two |
| paternal, maternal | Full observed parental fractions by role |
| paternal_haplotype, maternal_haplotype | Observed duo parent's transmitted contribution T, assigned to the corresponding role |

Both haplotype columns are present to select the phased four-design route. Trio and sibling regressions do not need those columns and leave them missing. The two components of X and each full parent vector sum to one. The two T components sum to **one half**. The exported T is already a contribution to X. Doubling it changes the duo coefficient and SE and makes them incompatible with the other designs.

The [native documentation](https://github.com/AlexTISYoung/snipar/blob/03a917e0fb2f3c76d79437212808a1cab02b87cb/docs/pgs.rst#L128-L218) allows the genotype scorer to include unphenotyped siblings in the sibship mean. With precomputed inputs the native reader uses the supplied mean. This export deliberately averages only retained siblings so the two fits use the same children. The `sibship` column is a fixed predictor in the sibling design. Separately, all designs share the same family variance component, multiplying a matrix whose entry is one for two rows with the same FID and zero otherwise. That term represents a random family intercept.

The exporter uses complete outcome, X and requested covariates. A trio needs both parent scores, a duo needs the observed parent's score and transmission, and a parentless sibship needs two complete children. If an otherwise eligible child fails parent or transmission QC, exclude that parent design's family. The standalone fit can fall back to sibling differences in some such families. Native grouping uses the parental IDs, so forcing that fallback would require erasing an observed parent. Native can also omit small or rank-deficient designs. Inspect `native.robust.designs.txt` before interpreting a pool. The optional comparison script checks the per-design counts and statuses and independently reconstructs the native pooled estimate, weights and SE from `native.robust.vcov.txt`. It stops if any nonempty design was skipped.

Observed parents with unknown roles are excluded, with counts, even when two parents are present. Swapping the two parent columns for **every** trio leaves the model space unchanged. Arbitrary family-specific swaps generally change it unless the parental effects are constrained to be equal. The native fit estimates separate coefficients. Pooling all duos under a single parent slot would also impose a common nuisance regression and give the slot a misleading biological label. To retain unknown roles use the separate fit with a reproducible parent order, interpret the controls by position, and check sensitivity to known-role subsets. Do not assign parental roles from genomic ancestry.

## Why results can differ on identical children

The [native score reader](https://github.com/AlexTISYoung/snipar/blob/03a917e0fb2f3c76d79437212808a1cab02b87cb/snipar/pgs.py) and [robust estimator](https://github.com/AlexTISYoung/snipar/blob/03a917e0fb2f3c76d79437212808a1cab02b87cb/snipar/pgs_robust.py) were run unmodified. The robust estimator fits four disjoint designs. Each has its own intercept and independent covariates.

| Stratum | Native direct predictor | Native score controls |
| --- | --- | --- |
| Siblings without parents | X | Sibship mean X |
| Trio | X | Paternal and maternal full scores |
| Paternal duo | Paternal T | Paternal full score |
| Maternal duo | Maternal T | Maternal full score |

For trios, subtracting half the parental sum from X is a reparameterization when both parent scores are controlled in the same order. For duos, T and T minus half the observed parent score likewise have the same direct slope conditional on that score. For siblings, a sibship mean control gives the same direct point estimate as demeaning in the absence of additional covariates and GRM under a common residual variance and shared family intercept. With other covariates or relatedness the native adjustment need not match unrestricted family fixed effects.

Native REML estimates common sibling and residual variances, optionally a sparse GRM variance, with separate fixed effects for each design. Each design uses its marginal GLS covariance. For design slopes b with covariance C, native pooling uses weights proportional to C⁻¹1, normalized to sum to one. The model SE is (1ᵀC⁻¹1)⁻¹ᐟ². The full covariance carries cross-design relatedness. Here “robust” names the family designs. These are model-based SEs conditional on the fitted covariance.

The [ordinary fit](estimator.md) instead estimates a common slope over stacked residualized rows, pools duo roles under one nuisance regression, removes sibling family means and uses family-cluster CR1 uncertainty. The [sparse fit](grm.md) fits the common slope by joint GLS including cross-design edges, with sibling contrasts, model SEs and a connected-component sandwich. All these uncertainties condition on the supplied scores. They omit uncertainty from ancestry inference, phasing and component selection.

## Synthetic results

Both checks use the same 88 synthetic children and a generating height slope of 10 per 1.0 A replacing B. The two routes use different inferred calls and phase inputs. No covariates or GRM were supplied for this table. Matched comparisons use identical children within each row.

| Score input | Children / families | Native robust β (model SE) | Matched ordinary β (CR1 SE) |
| --- | ---: | ---: | ---: |
| [FLARE A replacing B](../results/pgs_bridge/flare.json) | 80 / 42 | 8.716 (2.360) | 6.338 (2.906) |
| [Learned C1 replacing C2](../results/pgs_bridge/learned.json) | 77 / 40 | 11.123 (2.729) | 8.737 (3.419) |

Both excluded eight children with unknown parent roles. The learned route excluded three additional children for parental or transmission QC. In this run C1 correlated 0.998 with simulated A among retained children. That alignment is specific to this demonstration. All four native designs fit. For FLARE the 48 sibling observations yielded 8.372 by both approaches, receiving 78.0% of native meta-analysis weight. The six paternal duo observations had a native SE of 39.082 and only 0.36% weight. These small runs verify interoperability and units. They are too small to assess bias or coverage. The integration test separately runs the native CLI with synthetic covariates and cross-family GRM links and verifies that reversing the source labels reverses the slope and preserves its SE.

As a scale check, repeating the FLARE native fit with `--scale_pgs` multiplied both the direct slope and SE by 0.17901233, the proband fraction's standard deviation. The table reports the original unscaled run.
