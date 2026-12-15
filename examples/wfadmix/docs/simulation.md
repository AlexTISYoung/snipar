# What changes a within-family estimate?

The [forward experiment](equilibrium.md) follows joint mate choice across 20 generations including the final children. The matching exercises below describe single-generation sensitivity analyses.

Across 800 repetitions of 2,000 candidate families, the pooled ancestry slope averaged **2.006** for a true transmission target of 2. The empirical SD was 0.355, mean cluster SE 0.365 and 95% interval coverage 96.1%. The marginal association before enrollment averaged 3.883. These are synthetic outcome units per full A-for-B replacement. They describe the specified model only.

## Results

The [expanded summary](../results/expanded/summary.tsv) contains six analysis designs on each of two score scales per scenario. [Diagnostics](../results/expanded/diagnostics.tsv) show changes in composition and enrollment. Each row below summarizes the pooled ancestry fit. Bias is relative to the **pre-enrollment direct transmission target**, including in scenarios that deliberately break the estimating assumptions.

| Scenario | Target | Mean fit | Bias | SD of fits | 95% coverage | Shift in mean A, percentage points |
|---|---:|---:|---:|---:|---:|---:|
| Baseline | 2.000 | 2.006 | 0.006 | 0.355 | 96.1% | 0 |
| Null | 0 | 0.023 | 0.023 | 0.342 | 95.9% | 0 |
| Weak individual enrollment | 2.000 | 2.008 | 0.008 | 0.536 | 94.4% | 0.693 |
| Joint similarity | 2.000 | 1.781 | −0.219 | 0.488 | 91.9% | −0.010 |
| Joint similarity, null | 0 | −0.025 | −0.025 | 0.452 | 94.6% | −0.008 |
| Joint concordance, null | 0 | 1.674 | 1.674 | 0.448 | 5.3% | −0.007 |
| Mixed pairs | 2.000 | 1.989 | −0.012 | 0.427 | 92.1% | 0 |
| Trait-matched mixed pairs | 1.717 | 1.691 | −0.026 | 0.377 | 95.4% | 0 |
| Trait matching and enrollment | 1.716 | 1.396 | −0.320 | 0.529 | 90.6% | 2.217 |
| Effect heterogeneity | 2.331 | 2.342 | 0.011 | 0.386 | 95.0% | 0 |
| Residual phase switches | 2.000 | 2.654 | 0.654 | 0.364 | 54.8% | 0 |

The baseline null rejection rate was 4.1% with nominal 5% tests. Monte Carlo SE for a coverage proportion near 95% is about 0.8 percentage points with 800 repetitions. The mixed-pair 92.1% coverage deserves scrutiny. The baseline and weak individual biases are smaller than their Monte Carlo SEs of 0.013 and 0.019. The small mean shift does not rule out distortion under joint recruitment. In particular, similarity alone and a preference for *concordant signs* have different consequences under the null. The latter is a deliberately strong counterexample. No recruitment parameter was fitted to MCPS. The 0.9-point sensitivity allowance in the earlier project analysis applies to its chosen population benchmark and individual response model.

| Baseline analysis | Mean slope | Empirical SD | Mean cluster SE | Mean contributing families |
|---|---:|---:|---:|---:|
| Two parents | 1.968 | 0.678 | 0.675 | 600 |
| One parent | 2.020 | 1.127 | 1.124 | 600 |
| Siblings only | 2.028 | 0.436 | 0.429 | 800 |
| Any observed parent | 1.985 | 0.581 | 0.586 | 1,200 |
| All sibling differences | 2.017 | 0.381 | 0.379 | 1,098 |
| Pooled | 2.006 | 0.355 | 0.365 | 2,000 |

With residual switches the one-parent fit averaged 4.681 and all-sibling differences 1.999. A switch can introduce the other parent's contribution while preserving the total. In the [broader sweep](../results/simulation/summary.tsv), reducing the mean tract length by changing the ancestry redraw rate from 2 to 18 per Morgan reduced pooled rejection of zero at β = 2 from 99.6% to 62.4%. With a sibling effect of 1, the pooled mean was 1.558 and the all-sibling fit 1.263. Examine the trios, duos and sibling designs separately before pooling.

## Independent targets

1. **Direct transmission projection.** Fix the realized parental haplotypes and consider repeated independent meioses before recruitment or measurement error. For each parent the conditional covariance of two diploid-scaled gamete scores equals Δa′ K Δg / (16 L²). Here Δ denotes homolog differences, L is marker count and K is block diagonal with within-chromosome entries exp(−2d) at genetic distance d Morgans. This follows by taking the covariance of the ±1 homolog indicators under Poisson crossover parity. The denominator uses Δa on both sides. Sum the covariances and variances across the corresponding parents and repetitions **before** taking the ratio. For m children, trios give weight m to both parents, duos m only to the typed parent, and sibling differences m−1 to each. The same formula applies to the synthetic PC proxy with its own allele weights. The nuisance projection has no population covariance with the randomized deviations.
2. **Population association.** Compute Cov(X,Y)/Var(X) on all eligible children after mating and before recruitment. This is an unadjusted marginal slope including parental environment and any sibling term. Average it across repetitions. The population slope is independently defined on the score used for that row.
3. **Source contrast.** In the candidate pool before mate selection, the expected difference in tract trait value between A and B is β for the constant-coefficient scenarios. The independent residual tag has mean zero before matching. `sampled_tag_contrast` measures the actual difference among the formed pairs' haplotypes and `recruited_tag_contrast` among enrolled gametes. In the trait-matched mixed scenario those values are both about 1.459, compared with 2 in the original pool and 1.717 for the transmission projection. The heterogeneous scenario has no single prespecified constant source contrast. The `mean_direct` diagnostic averages the base family coefficient before adding tract tags.

The heterogeneous model sets the coefficient to 2 + 1.5 × [2(midparent − 0.5) + V/0.0025 − 1], where V is the conditional segregation variance. Its mean was 1.986, its information-weighted target was 2.331 and the marginal ancestry association was 4.990. The PC proxy's baseline direct target was 1.637 and the fitted mean was 1.646. Comparing that mean to 2 would mix units and targets.

## Generator and selection

[The generator](../../../snipar/wfadmix/simulate.py) draws parental mixing probabilities q independently from Beta(1.2,1.2). Each homolog redraws the source at a chromosome start and at Poisson events with default rate 6 per Morgan, retaining A with probability q. A second-pulse scenario overlays a younger A mosaic. Four independent chromosomes contribute 16 equally weighted markers each, spaced 1/16 Morgan apart. Meioses start independently on either homolog and switch according to Haldane parity. Conditional source-specific allele probabilities are 0.90 for A and 0.10 for B. The fixed synthetic PC proxy averages (allele − 0.10)/0.80 over both copies. The [real projection code](pc.md) instead uses SVD-derived loadings. The proxy isolates inheritance and scale without refitting an axis on each replicate.

The default family mix is 30% trios, 30% duos and 40% sibling-only. Parent-observed families have a second child with probability 0.25. Sibling-only families have two children and a third with probability 0.35. The default Y is inherited trait value plus twice the parental mean ancestry, family noise SD 0.6 and independent noise SD 0.7. Additional scenarios vary that parental term, sibling exposure to the other children's mean, phenotype architecture, ancestry assortment, family mix, symmetric 8% call errors, asymmetric loss of 18% of A calls, residual switches at 0.2 per Morgan and swapping the two gametes for 10% of children. Call errors here are independent marker perturbations. The [software benchmarks](local_ancestry.md) evaluate actual inference errors.

Mixed unions require opposite sides of q = 0.5. The trait-matched scenario draws independent standard normal tags u for each partner. Matching uses u + 2.5(q − 0.5), retaining mixed couples with probability exp[−0.5(gap/0.85)²]. An inherited tract carries β times its A indicator plus the parental u if its source is that parent's realized majority source. This mechanism makes mate choice change the tags present on tracts. It is a stylized model of between-source environmental differences and assortment.

Recruitment follows meiosis and phenotype generation. Weak individual enrollment has logit 0.5 + 0.10(X−0.5) + 0.085(Y−mean Y). Strong enrollment uses slopes 2 and 0.65. Joint models draw once per family. Define d = (X₁−X₂)/0.13 and e = Y₁−Y₂ for the first two children, setting both to zero for singletons. Similarity uses logit 1.3 − 0.8|d| − 0.8|e|. Concordance uses 0.25 + 1.4de. The selection code keeps recorded parents available and changes child inclusion. Recruitment can also alter the mix of designs.

## Reproduce

Run from examples/wfadmix after installation. The first command reruns 23 scenarios, 250 replications and 700 candidate families. The second runs 12 scenarios with 800 replications and 2,000 families using four worker processes and writes aggregate files under `aggregate/`. Both generate every genome in memory and read no participant records.

```bash
snipar-admix simulate --out runs/sweep --seed 7431 --families 700 --reps 250
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m scripts.expanded_simulation
```

See the [sweep settings](../results/simulation/settings.json), [expanded settings](../results/expanded/settings.json) and [expanded driver](../scripts/expanded_simulation.py). The latter run used NumPy 2.5.1, SciPy 1.16.3 and Python 3.12.13. Each stream uses the seed, CRC32 of the scenario name and replication number. Simulation coverage uses the estimated ratio target aggregated over the same replicates. This introduces a small additional Monte Carlo dependence for nonconstant targets. The tabulated `mcse_mean` is for the fitted mean only. The saved runs used the equivalent scalar normal-equation solver before the numerical switch to SVD. Expect small platform and rounding differences. All reported fit groups completed all planned repetitions.

## Joint assortment on ancestry and phenotype

Run the factorial experiment and an independent replication from the example directory. Both commands simulate from scratch. The [primary run](../results/assortment/summary.tsv) has 500 draws of 1,500 families per cell. The [replication](../results/assortment_check/summary.tsv) checks the ancestry-only and joint cells with 1,500 new draws apiece.

```bash
snipar-admix simulate --families 1500 --reps 500 --seed 110003 \
  --scenarios match_random match_ancestry match_phenotype match_both match_enrolled match_null \
  --out runs/assortment
snipar-admix simulate --families 1500 --reps 1500 --seed 230019 \
  --scenarios match_ancestry match_both --out runs/assortment_check
```

For each proposed pair, the matching phenotype is P = u + 2.5(q − 0.5) + ε, with u standard normal and independent ε of SD 0.5. Accept the pair before meiosis with probability exp[−0.5{(Δq/0.24)² + (ΔP/0.85)²}]. Single-factor cells omit the unused term. The random cell accepts all pairs. The same source-specific tract tags described above apply in every non-null cell. The joint null removes both the base effect and inherited tags but keeps parental environment and both matching terms. Strong individual enrollment occurs after mating and phenotype generation in the enrolled cell only. The experiment uses known tracts and transmissions to isolate these mechanisms. It does not simulate local ancestry errors or clustered recruitment.

| Matching | Spouse r, realized A | Spouse r, P | Transmission target | Marginal slope | Mean fit | MCSE of mean | Coverage |
|---|---:|---:|---:|---:|---:|---:|---:|
| Random | 0.000 | −0.001 | 2.000 | 3.874 | 2.009 | 0.021 | 93.6% |
| Ancestry | 0.580 | 0.152 | 2.001 | 3.914 | 1.934 | 0.021 | 93.8% |
| Phenotype | 0.124 | 0.708 | 1.892 | 3.803 | 1.902 | 0.021 | 93.8% |
| Both | 0.604 | 0.736 | 1.964 | 3.870 | 1.945 | 0.020 | 93.0% |
| Both, then enrollment | 0.606 | 0.736 | 1.966 | 3.870 | 1.618 | 0.027 | 90.4% |
| Both, null | 0.603 | 0.735 | 0 | 1.906 | −0.014 | 0.017 | 96.4% |

Each slope is in synthetic outcome units per full A-for-B replacement. In the [joint cell](../results/assortment/diagnostics.tsv) the average source tag contrast changes from 2 in candidate parents to 1.921 in formed pairs. A different weighting gives the transmission target of 1.964. Strong enrollment retains 59.3% of children, shifts mean ancestry by 8.21 percentage points and reduces the mean fit by 0.348 relative to its target. The joint null rejects zero in 3.6% of replicates. These models are illustrative.

The ancestry-only mean differed from its target by −0.067 in the first experiment, about three Monte Carlo SEs of the mean. The independent replication gives 2.003 vs 1.999 with coverage 95.4% for ancestry alone, and 1.966 vs 1.965 with coverage 95.7% for both. The Monte Carlo SE of the mean is about 0.011 in each replicated cell.
