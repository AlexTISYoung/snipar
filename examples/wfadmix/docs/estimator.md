# What the transmission slope measures

For two components the [native PGS exporter](pgs_bridge.md) can supply the existing robust direct-effect estimator. For a multi-source benchmark, see the [matched chromosome comparison](callers.md).

The target is the linear association of a **quantitative child phenotype** with random variation in inherited ancestry, given the parental genomes. Ancestry is a fraction from 0 to 1. Report slopes, SEs and confidence limits per **1.0 (100%) substitution** of the selected source for the baseline. This unit describes a linear slope. Actual within-family changes are usually much smaller, and a full substitution can lie outside the observed range. With more sources, fit all K−1 fractions simultaneously. In `--axes A C --baseline B`, the first coefficient is A replacing B at fixed C, and the second is C replacing B at fixed A. A PC unit is defined by the supplied projection. There is no common natural unit across panels.

The model adapts the observed transmissions in [Guan et al., Table 1 and Methods](https://doi.org/10.1038/s41588-025-02118-0). It works on integrated ancestry fractions or scores. The standard family fit pools transmissions by regression. The optional [sparse GRM fit](grm.md) estimates covariance across related families using the SNIPar mixed-model solver. [The implementation](../../../snipar/wfadmix/estimate.py) returns stratum-specific estimates and a pooled least-squares projection.

## Family contributions

Let X be the child's diploid fraction vector, P and Q the two observed parental fractions, and T the contribution from the observed parent. For ancestry, T is half that parent's transmitted haplotype fraction. For a centered additive PC, T is the undoubled centered haploid sum. Conditional on parental genomes, E[T] = P/2.

| Available information | Contrast D | Nuisance terms and outcome |
|---|---|---|
| Both parents | X − (P + Q)/2 | Intercept, P and Q separately, child covariates. Outcome Y. No phase label needed for X. |
| One parent and identifiable transmitted copy | T − P/2 | Intercept, P and child covariates. Outcome Y. The other gamete contributes to the residual. |
| Two or more full siblings without usable parental contrasts | X − mean of X in the sibship | Demean Y and each covariate in the same sibship. A pair contributes the ordinary pair difference through the origin. |
| No usable parent and one eligible child | None | Excluded. A genome-wide fraction alone has no observed within-family contrast. |

With A fractions 0.6 and 0.2 in a trio and child fraction 0.45, D is 0.05. With a single observed parent at 0.6 and a transmitted haplotype at 0.7, T is 0.35 and D is 0.05. Siblings at 0.45 and 0.35 yield deviations of ±0.05. A duo regression on the unhalved haplotype fraction would have a coefficient on a different scale.

A family enters one primary block. If any retained child's parental contrast is unavailable, the whole block falls back to sibling differences when possible. Phenotypes and covariates must be finite on contributing rows. A missing parent has blank ID and blank score. The file reader rejects scores for absent parents. Parents with known identity but unresolved roles can contribute to the combined model. Do not assign their sex-specific origin by haplotype order. Within a one-parent sibship this primary design uses only the observed side. A separate fit uses sibling differences across **all** eligible sibships. For an observed-parent comparison, pool the first two blocks. These estimates share observations.

## Estimation and uncertainty

Within each stratum, project D and Y off the indicated nuisance columns using least squares. Let R and v be the stacked residualized variables. The estimator solves R′R b = R′v by SVD, dropping no ancestry axis silently. A rank-deficient contrast, insufficient residual degrees of freedom or fewer than two families returns an explicit status. For a scalar, pooling weights the separate estimates by their residual contrast sums of squares. The model assumes a common slope for interpretation as one effect. Otherwise report each design and interpret the pooled result as a projection.

Use scores u_f = R_f′(v_f − R_f b), H = (R′R)⁻¹ and the covariance

    V = G/(G−1) H (Σ_f u_f u_f′) H

where G counts disjoint nuclear families. Intervals use t quantiles with G−1 degrees of freedom. The code reports the full covariance matrix, residual sums of squares, design condition number and contributing counts. Few clusters, high leverage and related families can undermine these intervals. Restrict to independent components or fit an appropriate extended-kinship model. For a contrast between two fitted axes, use V_aa + V_bb − 2V_ab for the variance of their difference. The residualization permits continuous prespecified covariates, e.g. measured age. Avoid adjusting for descendants of the exposure. This is a linear outcome model with no logistic or survival interpretation.

## Conditions and limits

Under a constant additive response, fair segregation and independent gametes conditional on the parental genomes give E[D | parents] = 0. The duo requires the transmitted deviation to be orthogonal to the other parent's gamete and residual conditional on the genomes. Family-shared exposures or parental nurture can correlate with P and Q. Mendelian centering removes their covariance with true D in expectation. Sibship demeaning cancels shared levels. Spousal assortment alone does not break these moments, but can change the effect distribution and the variance available to estimate it.

The assumptions include correct pedigree, consistent phase and ancestry labels, adequate coverage, no outcome-dependent selection inducing a residual association, and no sibling interference for a direct-effect interpretation. With a sibling effect γ on the mean of the other m−1 children, the sibling slope is β − γ/(m−1) in an otherwise homogeneous model. A mislabeled gamete, ancestry measurement error correlated between parent and child, transmission-dependent coverage or recruitment can bias both the slope and its uncertainty. A large observed-parent discrepancy is a reason to audit those mechanisms. The genomic exposure can tag linked variants and responses to inherited characteristics. The result does not identify an intrinsic difference between source populations.

For a single scalar, with a family-specific coefficient b_f applying to the whole fraction, the ideal contrast targets Σ w_f Var(D_f)b_f / Σ w_f Var(D_f) with design-specific multiplicities. For heterogeneous local effects or PCs replace the numerator by the corresponding conditional covariance with inherited trait value. This need not be a convex average of locus-specific effects. See [Veller, Przeworski and Coop](https://doi.org/10.1073/pnas.2401379121) and the [separate targets in the simulations](simulation.md).

## Optional larger-sibship analysis

[exact.py](../../../snipar/wfadmix/exact.py) provides a deliberately separate sensitivity analysis. Supply a family tuple of source codes, independently established transmitted physical homolog labels, common marker weights and child outcomes. Both arrays have shape children × two parental sides × markers. Codes start at 0. At every positive-weight site, each side must show homologs 0 and 1 across at least three full siblings. Labels −1 denote ambiguity. Repeated observations of the same homolog must agree. Per-site labels may be permuted across families and sites if consistent across siblings. The four source calls then determine the midparent fraction exactly, conditional on correct labels. A pair of different ancestries, an IBD probability over a threshold, or seeing one ancestry repeated does not certify coverage of four homologs.

Call `exact.compare(families, n_sources)` to fit child-minus-midparent and sibling-difference models on the same eligible families, omitting the last source. It never fills an unseen homolog. A complete mask may be rare. Certification must be invariant to relabeling parental copies and independent of residual outcomes. If all children sum to the parental expectation, the extra family-mean contrast has zero variance. Unbalanced counts can contribute information, but extra between-family noise can outweigh it. No routine power gain is assumed. This module accepts external evidence or known simulation truth. It never equates the branch's probabilistic IBD output to certainty.

## Check against published MCPS results

[Wang et al.](https://doi.org/10.1038/s41586-026-11039-9) used genome-wide ADMIXTURE fractions, with reference-based component assignment, and analyzed 39,714 relatives from 17,627 families. Supplementary Note 1 fits child and parental or sibship-mean fractions, accounting for shared family and genetic covariance. The continuous outcomes were adjusted and standardized. These models and ancestry inputs differ from this observed-transmission implementation. The published comparison uses IAM replacing EUR with AFR and EAS held fixed.

| Outcome | Population SD per 100% substitution (SE) | Within-family SD per 100% substitution (SE) |
|---|---:|---:|
| Height | −1.9841 (0.0268) | −1.5140 (0.2644) |
| Education, four levels | −2.0282 (0.0277) | −0.1208 (0.2594) |
| Education, 14 levels | −2.2080 (0.0278) | 0.0162 (0.2395) |

The [audit output](../results/mcps.json) reads Supplementary Tables 3–4 and records the file digest. The separate pair approximation in Supplementary Note 2 gives SE = √[(1−ρ)/(N σ²)] = 0.2268 for N = 29,796, ρ = 0.41 and segregation variance 0.000385. A two-sided 5% test at β = 0.5 has power 0.5967 using noncentrality (β/SE)². Adjusting for a second fraction correlated at −0.51 gives SE 0.2637, close to the table's 0.2644. These are checks on the summaries, not a refit of individual MCPS data.
