# Twenty generations of joint ancestry and phenotype assortment

This experiment asks how mate choice changes the ancestry variation siblings inherit, the association of ancestry with the rest of the genome, and the coefficient estimated from Mendelian transmission. It follows a closed population forward from one founder generation. It complements the [one-generation matching sensitivity analysis](simulation.md). All quantities here come from synthetic haplotypes with known ancestry and parental origin. No donor panel, phenotype cohort or fitted demographic parameters enter.

## Interpreting the time horizon

The hard maximum is **20 generations including the study children**. Starting with founders at generation 0, the model forms generations 1–19 and then mates the generation 19 parents once to obtain the generation 20 children. The ancestry distribution is still changing at the endpoint. The name of the command describes its stability check. The results are a finite-horizon experiment.

Under joint assortment the average true tract length declined from **33.35 cM at generation 5 to 9.90 cM at generation 20**. Counting only changes at the 128 assayed markers would have given 13.23 cM at the endpoint. The marker grid missed changes between loci and at chromosome ends.

| Joint assortment generation | True mean tract, cM | Marker proxy, cM | Variance of X | Correlation of X and U | Mean gamete variance | Transmission slope |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 100.00 | 100.00 | 0.09560 | 0.001 | — | — |
| 1 | 73.92 | 75.11 | 0.08192 | 0.054 | 0.003132 | 1.998 |
| 5 | 33.35 | 36.09 | 0.04501 | 0.174 | 0.002163 | 1.759 |
| 10 | 18.95 | 22.06 | 0.02304 | 0.227 | 0.001474 | 1.852 |
| 15 | 13.05 | 16.29 | 0.01351 | 0.222 | 0.001084 | 1.975 |
| 20 | 9.90 | 13.23 | 0.00902 | 0.196 | 0.000845 | 2.059 |

Here each generation's transmission slope averages the conditional ratio across populations, with all parents weighted equally. The pooled estimator's target below uses design-specific weights and aggregates the numerator and denominator separately.

**The stability criterion failed.** Only 85 of 154 checks across all models and 9 of 26 under joint assortment passed. In the joint runs, mean X and both diversity measures were stable. Spouse correlations, genetic and background variance and the transmission slope met the margins comparing generations 17–20 with 13–16, but failed against 9–12. Ancestry variance, conditional gamete variance, phenotype variance, tract length, adjacent ancestry LD and the ancestry–background correlation failed at both comparisons. Comparing 17–20 to 13–16, mean tract length fell by about 21% and ancestry variance fell by about 29% on the geometric mean scale. Average loss of expected heterozygosity was at most 0.124% across all scenarios and allele sets.

## Within-family estimates in generation 20

| Mating and observation | Parent r, X | Parent r, Y | Transmission target | Marginal slope | Pooled mean | MCSE of mean | 95% coverage |
|---|---:|---:|---:|---:|---:|---:|---:|
| Random | −0.002 | −0.001 | 2.005 | 3.066 | 2.034 | 0.033 | 92.7% |
| Ancestry | 0.534 | 0.035 | 2.003 | 3.630 | 1.992 | 0.031 | 95.1% |
| Phenotype | 0.017 | 0.495 | 2.107 | 4.836 | 2.048 | 0.035 | 95.1% |
| Joint | 0.515 | 0.476 | 2.065 | 6.048 | 2.070 | 0.031 | 96.1% |
| Joint with enrollment | 0.515 | 0.476 | 2.065 | 6.048 | 1.390 | 0.043 | 87.5% |
| Joint, source-null | 0.499 | 0.457 | 0.058 | 2.948 | 0.070 | 0.033 | 95.1% |
| Joint, complete direct null | 0.498 | 0.455 | 0 | 1.586 | −0.010 | 0.021 | 94.3% |

Each row summarizes 384 independent populations of 2,048 couples. The joint trio, duo and sibling-only means were 2.112, 1.999 and 2.064, with respective targets of 2.064, 2.081 and 2.054. Joint enrollment retained 59.8% of children, shifted mean ancestry by 0.0174 on the 0–1 scale and left an average of 1,311 informative families. The pooled bias was +0.005 with Monte Carlo SE 0.030 in the full joint sample and −0.675 with Monte Carlo SE 0.042 after enrollment. The complete direct null rejected zero in 5.7% of populations. The Monte Carlo SE of coverage near 95% is about 1.1 percentage points. The common transmission target is estimated from the same populations.

### Larger replication

At the same 20-generation horizon, 128 independent populations of 4,096 pairs per generation provided a [second joint-assortment run](../results/equilibrium/check_summary.tsv). The pooled mean was 2.040 against a transmission target of 2.056. The bias was −0.016 with Monte Carlo SE 0.036. Enrollment reduced the mean to 1.400. Its bias was −0.656 with Monte Carlo SE 0.048. Spouse correlations were 0.515 for ancestry and 0.477 for phenotype. [The exact ancestry tracts](../results/equilibrium/check_trajectories.tsv) averaged 9.91 cM, compared with 13.24 cM from the marker grid. Only [9 of 26 checks](../results/equilibrium/check_convergence.tsv) passed. Increasing population size alone did not stabilize the ancestry distribution.

## Reproduce

Run from the installed SNIPar example directory. The generator uses NumPy, SciPy and Numba. Worker threads parallelize independent populations. The first call compiles the meiosis and mating loops.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  snipar-admix equilibrium --families 2048 --generations 20 \
  --window 4 --reps 384 --workers 7 --seed 98147 --out runs/equilibrium
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  snipar-admix equilibrium --families 4096 --generations 20 \
  --window 4 --reps 128 --workers 3 --seed 21899 --scenarios both --out runs/check
```

The [settings](../results/equilibrium/settings.json) give the intensities and seeds. `--scenarios random ancestry phenotype both source_null null` names the six trajectories in their fixed seed order. Omitting it runs all six. `both` also generates a paired enrollment arm using exactly the same final families. The seed for each run comes from NumPy SeedSequence with the master seed, fixed scenario index and zero-based replicate. Its first 32-bit value seeds the Numba population engine and the second seeds the observation design. All forward seeds in the reported run were distinct. Runs used Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1 and Numba 0.68.1.

The second command generates the files archived with the `check_` prefix. On macOS, the main run took 66.2 seconds wall time and 415.0 CPU seconds, with a peak resident size of 546.5 MiB across seven worker threads. The larger replication took 22.1 seconds wall time and 53.0 CPU seconds with a peak of 607.9 MiB across three worker threads. Measurements included compilation and used Python's monotonic clock and `resource.getrusage(resource.RUSAGE_SELF)`. Timing and memory depend on the host.

## Population, genetic architecture and mate choice

1. **Founders.** Each population begins with 4,096 adults. Draw q independently from Beta(1.2, 1.2) for each adult. Its eight chromosome copies independently start entirely A with probability q and entirely B otherwise. There are four chromosome pairs of length 100 cM each. Each chromosome has 32 equally weighted loci at the midpoints of 3.125 cM intervals. At every locus each copy independently receives a trait allele b drawn from Bernoulli(0.5), with the same frequency within A and within B. A joint haplotype stores ancestry a and b at each locus. Only the founders receive new alleles.
2. **Trait.** For L = 128, define X = Σa/(2L) and U = (Σb − L)/√(L/2). Both sums include both copies. X runs from 0 to 1. U has unit founder variance in expectation. The direct genetic value is G = β(X − 0.5) + hU. The effect of replacing **1.0 of B by A** while holding U fixed is β. At baseline β = 2 and h = 1. Offspring phenotype Y = G + 2(midparent X − 0.5) + family environment + individual noise. The last two terms are independent centered normals with SD 0.6 and 0.7, newly drawn each generation. At founding, substitute own X for midparent X and draw independent Gaussian noise of variance 0.85. Source-null sets β = 0 and keeps h = 1. The complete direct null sets both to zero and retains the parental environment.
3. **Mate choice.** Randomly split adults into two equal pools, placing both siblings in the same pool to prevent sibling unions. Founders are grouped arbitrarily in pairs for this split. Every adult is used exactly once, so mate choice itself causes no differential fertility. Start with a random permutation of partners. For each of six sweeps, randomly group current couples in disjoint pairs. For each two-couple group choose between the two possible pairings with probability proportional to exp(−D/2), where D is the sum over the two proposed couples of wₓ(ΔX)²/Var(X) + wᵧ(ΔY)²/Var(Y). Standardize using this generation's adult population variances. The weights are (0, 0), (0.9, 0), (0, 0.8) or (0.9, 0.8). Both nulls use joint matching. Six sweeps define a finite matching rule. Resulting spouse correlations are measured, never imposed.
4. **Inheritance.** Each pair has exactly two children by independent meioses. At each chromosome start, choose one parental homolog with equal probability. Draw successive crossover spacings independently from an exponential distribution of mean one Morgan. Every crossover switches homologs. This gives probability [1 − exp(−2d)]/2 of an odd number of switches over d Morgans, including multiple switches between typed loci. The same crossover events determine the continuous ancestry path and both genetic labels at every assayed locus. The children replace the entire adult population. There is no mutation, migration or new founder sampling. Each population supplies one study cohort. Intermediate generations are dependent observations.
5. **Observation.** Assign final families independently to trios (30%), duos (30%) or untyped-parent sibships (40%). The joint and enrolled arms share the exact same parents, children, outcomes, typed parent and family-design assignment. Both children are observed in the full arm. The enrollment arm keeps children independently conditional on X and Y, with logit 0.5 + 2(X − 0.5) + 0.65(Y − mean Y). Typed parents remain available. Singleton sibships without a typed parent no longer contribute.

## Measuring ancestry segments

Each founder chromosome starts with one ancestry state and no internal changes. For every inherited interval the simulator copies all ancestral breakpoints inside that interval and adds a breakpoint at the crossover only if the flanking ancestries differ. It keeps a variable-length list of exact switch coordinates. A crossover between regions of the same source does not split the ancestry tract.

For each population and generation, `mean_tract_cm` divides total map length across all haplotypes by the number of chromosomes plus the number of internal ancestry changes. Chromosome ends censor tracts and are counted as segment boundaries. The result is the mean length of the segments actually present on this simulated map, with no extrapolation beyond its ends. The reported trajectory averages these population means. `marker_tract_cm` uses just the ancestry changes visible between consecutive midpoint markers on each chromosome. This proxy misses changes at the ends and pairs of changes between markers. Ancestry scores for the regression remain marker averages so that the conditional transmission calculation is exact for the fitted score.

## What counts as approximate equilibrium?

[Generation trajectories](../results/equilibrium/trajectories.tsv) give one mean and Monte Carlo SE per population moment at each generation from 0 to 20. A row is indexed by birth cohort. Spouse correlations and segregation moments refer to the parental pairs producing that cohort and are undefined for the founders. The other moments describe the cohort itself. The working criterion is stability of prespecified ensemble moments over three late windows. No drift-free stationary distribution is assumed. A closed finite population can eventually fix alleles.

For each independent population compare the mean of generations 17–20 to the means of 13–16 and 9–12 separately. Measure relative changes by log ratios, and other changes by differences. The [equivalence checks](../results/equilibrium/convergence.tsv) require the absolute mean paired change **plus** a simultaneous confidence half-width to fit inside each tolerance. The half-width is the Monte Carlo SE of paired changes times a two-sided Bonferroni-adjusted Student t critical value for all checks at familywise 5%. Failure means stability has not been demonstrated at that precision. Repeated generations within one population never count as independent draws.

| Quantity | Acceptance margin |
|---|---|
| Variances of X, U, G and Y and mean continuous tract length | Absolute log ratio ≤ log(1.03), omitting constant G under the direct null |
| Mean conditional gamete variance of ancestry | Absolute log ratio ≤ log(1.025) |
| Mean X and within-adult correlation of X with U | 0.01 and 0.02 respectively |
| Spouse correlations for X and Y | 0.015 each |
| Adjacent-marker ancestry LD | 0.002 in mean signed haploid covariance units |
| Mean conditional transmission slope | 0.12 outcome units per full ancestry replacement |
| Mean expected heterozygosity 2p(1−p) across loci | Separate founder-to-final relative change within 2% for ancestry and background alleles |

Equal reproduction reduces drift. Monitoring both sets of allele frequencies checks for large losses of diversity that could mimic an equilibrium. These cutoffs are operational choices for the simulated scale. They do not establish stability of every allele frequency, tract distribution or effect for a human population.

## What the regression estimates

The [implementation](../../../snipar/wfadmix/equilibrium.py) runs the same [six observed-family fits](estimator.md) used for VCF-derived scores. Trio predictors use X minus midparent X. A duo uses the observed gamete's fraction divided by two minus half its parent's X. Sibling rows use differences from family means. Every result in the [summary](../results/equilibrium/summary.tsv) uses outcome units per 1.0 ancestry substitution. Designs observed with and without enrollment are compared to their common **pre-enrollment** target.

For each parent let Δa and Δb be the two homolog differences at every locus. K is block diagonal across chromosomes with within-chromosome entries exp(−2d). The conditional variance of that parent's transmitted contribution is V = Δa′KΔa/(16L²). Its covariance with the transmitted genetic contribution is C = βV + h Δa′KΔb/[8L√(L/2)]. These are independent of the two realized meioses used for estimation. The target is ΣC/ΣV, summed across parents and populations with design weights. Trios count both parents twice, duos the observed parent twice, and sibling differences both once. The parental mean and shared family environment have zero conditional covariance with the randomized deviations.

The source contrast β, the transmission target and the unadjusted child slope Cov(X,Y)/Var(X) need not agree. The latter includes the parental environment. Assortment can make ancestry track the inherited background, even when its alleles were independent of origin among founders. `bias_mcse` includes uncertainty in the target and its covariance with the fitted mean, using the ratio's linearized influence. Reported family-cluster intervals use the actual estimator. Shared ancestors across nuclear families and between-population variation in the target are possible reasons that empirical coverage differs from nominal coverage.

The summary distinguishes coverage of the common target across populations (`coverage`) from coverage of the transmission target implied by the actual parents and design in each run (`conditional_coverage`). The latter compares each fitted interval to its own weighted ΣC/ΣV. `target_sd` measures dispersion of these individual population targets. `conditional_error_sd` measures dispersion of the differences between the fits and those targets.

The simplified map covers four chromosome pairs with 128 loci. Results depend on the map, marker spacing, starting phase, mate choice and genetic architecture. Extrapolation to dense human genomes would require a different map and demographic calibration. Local ancestry and parent of origin are observed without error in this experiment. It does not model phenotype ascertainment outside the specified enrollment rule.
