# Relatedness across families

Use `pgs.py --transmission grm` for a pooled multi-source analysis when some nuclear families are genetically related to each other. This optional fit requires the SNIPar development package. It uses the same [sparse pair reader and family matrix as the SNIPar PGS analysis](https://github.com/AlexTISYoung/snipar/blob/e2afa3c65e486503a97da92f01e18a90862a8e43/snipar/pgs.py#L920) and [LinearMixedModel sparse factorization](https://github.com/AlexTISYoung/snipar/blob/e2afa3c65e486503a97da92f01e18a90862a8e43/snipar/slmm.py#L790).

## Run the example

From the example directory with SNIPar installed, generate 2,400 synthetic families and estimate two coefficients relative to C.

```sh
python scripts/grm_demo.py --families 2400 --out runs/grm
pgs.py --transmission grm --scores runs/grm/scores.tsv --axes A B --baseline C \
    --covariates covariate --grm runs/grm/relatives.seg --sparse-thresh .05 \
    --out runs/grm/model.json
```

The score file has the same columns and eligibility rules as [the observed-family fit](estimator.md). Retain all K components in the table, give K−1 axis names, and choose one omitted source. An estimated component can be named by a consistent index when its population identity is unknown. The same index must refer to the same component throughout the panel. A and B can represent estimated components without a population label. Pure-source samples are valid. A family with zero transmission contrast supplies no raw variation for that contrast and may help estimate nuisance effects and covariance. The output reports how many families have zero raw contrast in every included direction. A global rank failure after controls prevents the requested contrasts from being identified.

The sparse input is an uncompressed, whitespace-delimited KING-style table with header `ID1 ID2 PropIBD` or `ID1 ID2 relatedness`. Use the **coefficient of relationship**, approximately 0.5 for ordinary full siblings. Double a conventional kinship coefficient before using it. Use the same string child IDs as in the score table. Include both sibling and across-family edges once per unordered pair. Omit self-pairs. Unit diagonals are added for every eligible child, including those absent from a sparse edge list. Only eligible pairs strictly above the cutoff are retained. Check the reported pair counts against the study inputs. Missing links are treated as zero, so a file limited to sibling pairs cannot capture relatedness across families. The reader rejects retained pairs above 0.8 and duplicate edges. An indefinite projected kernel prompts review of thresholds and edge values. A GRM cannot repair an incorrectly inferred pedigree.

## Model and uncertainty

Define D by the observed information on each row. Trios use the offspring minus half the sum of the two parental scores. Duos use the transmitted contribution minus half the observed parent score. Fallback sibling rows use offspring scores. C contains intercepts and measured parental scores for each parent design, plus separate covariate effects by design. Let H be identity on the parental designs and an orthonormal Helmert contrast matrix within each remaining sibship. A sibship of size n supplies n−1 contrasts, removing an unrestricted family mean. Each child appears once in the pooled fit.

For the sparse relationship matrix K, the family matrix S with entries 1 for a shared family and 0 otherwise, and the transformed fixed effects X, use

```text
X = H [D C]
V = H (σ²g K + σ²f S + σ²e I) Hᵀ
b = (XᵀV⁻¹X)⁻¹ XᵀV⁻¹ H y
```

Fit the common slopes simultaneously over all designs. The code keeps the cross-family and cross-design covariance in V. It removes linearly dependent nuisance directions. It checks the rank of the remaining ancestry contrasts and the linear independence of the restricted covariance kernels. For example, with only within-sibship differences the family component vanishes. The output lists omitted redundant directions. In that case interpret fitted variances as effective parameters of the retained covariance model.

For REML, write V = σ²e W with nonnegative genomic and family variance ratios. For each W compute the GLS residual quadratic q using W⁻¹, and d = rows(X) − rank(X). Profiling σ²e = q/d leaves the criterion log|W| + log|XᵀW⁻¹X| + d log(q/d), up to constants. The optimizer uses log(1 + ratio) bounds from 0 to 18 and stops with an error on reaching the upper limit. SNIPar supplies the sparse solves and log determinant. The optional argument `--variance-components .6 .35 .5` instead fixes the genomic, family and residual **variances** in that order. Those numbers correspond to this synthetic generator only.

The primary SEs are the square roots of the diagonal of the ancestry block of (XᵀV⁻¹X)⁻¹, with normal Wald intervals. They are conditional on the estimated covariance, assuming the specified mean and random-effect structure. A secondary sandwich sums GLS score contributions within each connected component of the original retained GRM plus nuclear-family links. It multiplies by G/(G−1) and uses t quantiles with G−1 degrees of freedom for G such blocks. This requires many independent components, none dominating the sample, and negligible residual dependence between them. If there is one connected component only model-based intervals are available. Threshold and covariance sensitivity analyses are important for sparse or heavily connected cohorts. Neither variance estimator propagates uncertainty in local ancestry calling, phasing or component alignment.

## Synthetic checks

[The larger regression check](../results/grm/three_source_large.json) contains 4,160 children from 2,400 families, including 240 homogeneous single-source families. In total 410 families have zero raw contrast. There are 1,200 retained between-family edges and 1,200 connected components. The simulated mean uses the design-specific transmission predictors directly. Each first-child pair across adjacent families has relationship 0.15, with sibling relationship 0.4. The generating genomic, family and residual variances are 0.60, 0.35 and 0.50.

| Coefficient per full fraction | Generating | Estimate | Model SE | Component sandwich SE |
| --- | ---: | ---: | ---: | ---: |
| A replacing C, B fixed | 0.900 | 1.067 | 0.214 | 0.216 |
| B replacing C, A fixed | −0.700 | −0.601 | 0.196 | 0.193 |

Slopes, SEs and intervals use the same 1.0 (100%) substitution scale. In [the 240-family run](../results/grm/three_source.json) the genomic variance estimate landed on zero. This small example illustrates the uncertainty of fitting separate genomic and family effects. The test suite checks both SE calculations against dense GLS with explicit sibling-family indicators, REML stationarity against the dense restricted likelihood, and equivalence of point estimates to the observed-family estimator under identity covariance.

The [repeated simulation](../results/grm/check.json) ran 250 independent 240-family draws, seeds 2940–3189. Estimated biases were +0.022 and +0.021, with Monte Carlo standard errors 0.045 and 0.040. Model-based 95% intervals covered 94.8% of draws on each axis, while connected-component intervals covered 95.6% and 94.4%. The genomic variance reached the zero boundary in 23.6% of draws. These are checks under a correctly specified synthetic covariance, with error-free observed compositions. They do not assess LAI transfer or robustness to relatives missing from the sparse file. Reproduce using `python scripts/grm_validate.py --out runs/grm/check.json` in the installed SNIPar environment.
