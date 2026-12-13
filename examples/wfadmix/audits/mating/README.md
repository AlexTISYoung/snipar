# Does matching on phenotype change the genetic contrast between ancestry segments?

**Yes, in the first admixed generation in this model.** When the source means differ genetically by one phenotype SD, and mates are chosen on both phenotype and ancestry, the A founders in mixed couples have mean genetic value +0.379 and their B partners −0.378. The corresponding means across the entire founder population are about +0.5 and −0.5. The genetic contrast among the founders of mixed families is therefore about 24% smaller. Transmission remains Mendelian. Which genetic backgrounds make it into informative families has changed.

For a derivation of the generation-20 reversal and a population model with continued rare mixed unions, see the [human-map study](../transmission/README.md) and its [mathematical note](../transmission/transmission.pdf).

## How much changed

Each row averages 192 independent simulated populations of 4,096 couples. The genetic difference is one within-source founder phenotype SD and the environmental difference is zero. Spouse correlations refer to the founder generation. The last three columns are SD per full A-for-B replacement. Parentheses give Monte Carlo standard errors of means.

| Matching | Mixed unions | Spouse correlation in phenotype | Genetic gap in mixed unions | F2 transmission target | F2 trio estimate |
|---|---:|---:|---:|---:|---:|
| Random | 50.0% | 0.000 | 1.003 (.002) | 1.003 (.002) | 1.009 (.009) |
| Ancestry | 20.7% | 0.117 | 0.999 (.002) | 1.000 (.003) | 1.023 (.013) |
| Phenotype | 44.9% | 0.496 | 0.775 (.002) | 0.776 (.002) | 0.788 (.010) |
| Both | 21.1% | 0.487 | 0.757 (.002) | 0.755 (.003) | 0.758 (.014) |
| Strong phenotype | 42.8% | 0.676 | 0.678 (.001) | 0.678 (.002) | 0.685 (.009) |
| Ancestry and strong phenotype | 24.6% | 0.656 | 0.678 (.002) | 0.672 (.003) | 0.663 (.012) |

Ancestry matching alone reduces the number of mixed unions while leaving the mean genetic gap close to one. Under joint matching, the F1 gap across all A and B copies is 1.000, but the mean signed contrast between opposite-source homologs within F1 individuals is 0.755. The root mean square difference between opposite-source chromosomes falls much less, from 3.000 to 2.891. A mean shift says little about the similarity of individual pairs of chromosomes.

An independent check with 384 populations of 8,192 families gives a joint-matching gap of 0.7594 (.0011), target of 0.7582 and estimate of 0.7657 (.0066). Nominal 95% trio intervals cover the population-specific target in 95.6% of those replicates. The typical reported SE for a single study is 0.134. In the primary stronger joint condition, the observed F2 target falls 0.0054 (.0015) below the mixed genetic gap. This is the largest standardized discrepancy in the [checks](checks.md). The equalities below are expectations over inheritance, with finite simulation error.

### Why timing matters

Under continuing joint matching, the average gap across copies from admixed people, the local genetic gap and the genome-wide transmission target diverge as recombination and mating redistribute ancestry. The first three measurements refer to the parents of the indicated children. The sibling slope uses those children's phenotypes.

| Children | Gap across copies in admixed parents | Local gap | Transmission target | Sibling slope |
|---|---:|---:|---:|---:|
| F2 | 0.755 | 0.755 | 0.755 (.003) | 0.726 (.016) |
| F3 | 0.839 | 0.784 | 0.788 (.003) | 0.772 (.014) |
| F5 | 0.967 | 0.823 | 0.839 (.003) | 0.841 (.016) |
| F10 | 1.004 | 0.899 | 0.954 (.003) | 0.935 (.018) |
| F20 | 1.003 | 0.965 | 1.068 (.005) | 1.076 (.023) |

By F20 contributions linked to the ancestry markers increase the transmission slope above the original gap even though the mean local gap is still slightly smaller. These simulations provide no universal attenuation factor or assurance of equilibrium. See the [trajectory](primary_trajectory.tsv) for all generations.

### Does the source of the phenotype difference matter?

Yes. Under joint matching, a gap caused by environment alone can select an opposing genetic gap into mixed families. The direction of selection reverses when the environment reverses the ordering of phenotype means. Each of these additional conditions averages 128 populations of 4,096 couples.

| Source genetic difference | Source environmental difference | Mixed phenotype gap | Mixed genetic gap | F2 target |
|---:|---:|---:|---:|---:|
| 0.5 | 0 | 0.236 | 0.368 | 0.372 (.003) |
| 1 | 1 | 1.294 | 0.646 | 0.644 (.004) |
| 1 | −1 | −0.004 | 0.997 | 0.997 (.003) |
| 1 | −2 | −0.515 | 1.241 | 1.241 (.004) |
| 0 | 1 | 0.521 | −0.241 | −0.242 (.003) |
| 0 | 0 | 0.000 | 0.000 | −0.007 (.003) |

The [founder](extended_founders.tsv), [F2](extended_trajectory.tsv) and [validation](extended_validation.tsv) tables include all four matching regimes for each condition. The observed mixed genetic gaps agree with the conditional predictions below to within 1.83 Monte Carlo SE across these 24 conditions.

## What changes in this experiment

The earlier [forward simulation](../../docs/equilibrium.md) started with variation in ancestry across chromosomes within many founding individuals. It analyzed the twentieth generation after repeated mating, and imposed a parental environmental shift alongside the direct genetic component. Its `source_null` changed the genetic effect while retaining that environment. This made it difficult to isolate the selection of source-specific genetic backgrounds into the **first mixed unions** and to determine which part of that selection survives recombination.

Here the founders are entirely A or entirely B. The primary comparison has a one-SD genetic difference between the source means and **zero environmental mean difference**. No person is removed by mating or recruitment. We can therefore distinguish the genetic values represented among all founders from the values represented by people in mixed unions. All genotypes, phenotypes and source names are synthetic. This example does not estimate the magnitude of selection in any real population.

## A conditional prediction

Let G denote total diploid additive genetic value, P the phenotype used for matching, X the fraction of A, and let Δ mean A minus B. One phenotype unit is one **within-source** founder phenotype SD. Within either source the variance of G is h² = 0.5 and independent Gaussian noise has variance 0.5. The genetic and environmental mean differences are d and e. A founder's phenotype is P = G + e(X − 0.5) + noise. The source difference in mean P is therefore d + e.

Let M mean that a founder pair has one partner from each source. Pair assignment uses only X, P and random numbers. Under the Gaussian architecture, conditional regression of G on P within source gives slope h². Residual genetic value after this regression is independent of the entire matching process. Consequently,

```text
E[ΔG | M] = d + h² { E[ΔP | M] − (d + e) }.
```

This identity is valid for one-to-one matching. It needs the mean **signed** phenotype gap among the resulting mixed couples. A single spouse correlation in the entire population cannot substitute for that gap. The simulation measures the conditional phenotype gap and predicts the genetic gap from it. This check makes no assumption that matching is perfect or that each mixed couple's two genomes have similar values.

A second prediction concerns dispersion. Each F1 child of mixed founders receives one A and one B homolog on each chromosome. Measure a haploid chromosome's genetic value by its mean per-locus contribution, in full-replacement units. For C chromosomes this value has variance 2C h² within source, and its conditional mean given the transmitting founder's G is G. Conditional variance is (2C − 1)h². Independent meioses from the two partners then imply

```text
E[(A chromosome − B chromosome)² | M]
    = E[(G_A − G_B)² | M] + 2(2C − 1)h².
```

With C = 4 the extra term is 7 SD². Thus even a marked reduction in the **mean signed contrast** can produce only a modest reduction in the root mean square difference of individual homologs. The linked local contributions across a chromosome remain noisy. These averages are chromosome scores rescaled to a full A-for-B replacement, not changes in an individual's total phenotype from one chromosome.

## Where family information enters

- **F0 parents → F1 children.** Each parent has known unmixed origin, so any two siblings have exactly the same ancestry fraction, even if their parents have different origins. This cross provides no within-family variation in ancestry.
- **F1 parents → F2 children.** F1 individuals from mixed unions are the only people whose gametes vary in ancestry. Offspring of same-source founders still participate in the population and can mate with these F1 individuals. Their own gametes contribute no ancestry variance. F2 is the first cohort with an estimable within-family contrast.
- **Later children.** Every pair has two children. As recombination redistributes blocks of ancestry and couples continue to form, descendants of the original same-source pairs also contribute informative transmissions. An early conditional contrast need not persist at the same magnitude or even on the same side of the founder contrast.

For each parent let a and g be the homolog differences in local ancestry indicator and local additive contribution at each of L = 128 assayed loci. Let K be block diagonal across chromosomes, with entry exp(−2s) for map separation s Morgans on the same chromosome. The expected ancestry variance of a gamete's contribution to the diploid score is a′Ka/(16L²). Its covariance with the gamete's genetic contribution is a′Kg/(16L²).

| Saved measure | Definition for the parents of the named child cohort |
|---|---|
| `tag_all` | Mean genetic contribution of all A copies minus that of all B copies, weighted equally across midpoint markers. |
| `tag_admixed` | Same contrast restricted to people with 0 < X < 1. |
| `local_gap` | At sites with discordant homolog ancestry, the signed A minus B difference within parent. Equivalently Σa′g / Σa′a. Parents with no local discordance contribute no weight. |
| `transmission_target` | Whole-genome transmission projection Σa′Kg / Σa′Ka. This weights each parent by its ancestry segregation variance and includes contributions linked to the transmitted ancestry. |
| `sibling_g`, `sibling_y` | Fitted within-sibling slopes for genetic value and observed phenotype, using Σ(ΔX Δoutcome) / Σ(ΔX)² across sibling pairs. Here Δ denotes a sibling difference. |
| `marginal` | Child-level Cov(X,P) / Var(X) without within-family adjustment. |

In F1 mixed-origin parents the vector a is all +1 or all −1. Every such parent has the same ancestry segregation variance. Each genetic contribution along its A homolog has expected value equal to its A founder's genetic value, conditional on founder genetic value. The corresponding statement holds for B. This follows from exchangeable Gaussian effects and Mendelian inheritance. Therefore, **in expectation over the F1 gametes**, both the local gap and F2 transmission projection equal the mixed founders' conditional genetic gap. Random gamete sampling makes the empirical values differ. With nonexchangeable effects, unequal map coverage or differential fertility, the equality requires reconsideration. The unselected population gap can remain unchanged while the informative gap changes.

The F2 trio fit uses the [WFAdmix regression](../../../../snipar/wfadmix/estimate.py) with the child's X minus midparent X, both parental fractions and an intercept as controls, and a family-cluster standard error. All slopes use the fraction scale from 0 to 1. The two-child sibling slope is the closed form of the corresponding family fixed-effect fit. These estimators have access to exact transmissions and ancestry. No measurement of ancestry from genotypes is required for this mechanism.

## Population and inheritance assumptions

Each population has equal numbers of A and B founders. Four independent chromosome pairs each span one Morgan with 32 equidistant midpoints. For ancestry indicator a in {0,1} and independent standard normal Z the founder contribution at a locus is d(a − 0.5) + √(2L h²) Z. Average all 2L copy contributions to obtain G. The same physical homolog transmits both local ancestry and local genetic value at each locus, through every generation. Each meiosis starts from a random homolog per chromosome and switches at successive crossover spacings drawn independently from an exponential distribution with mean one Morgan. Multiple crossovers between markers are allowed. This model represents additive effects within DNA segments by continuous values sampled at markers. It does not assign a fixed genetic value to every tract of a given source.

Each child receives the parental environmental term e(midparent X − 0.5) and fresh independent noise of variance 0.5. This environmental term is identical for siblings. It can affect future mating but has zero covariance with randomized transmission conditional on parents. An environmental effect responding to the child's own inherited ancestry would have different implications.

The simulation reuses [the matching rule](../../../../snipar/wfadmix/equilibrium.py). Split adults into two pools, assigning siblings to the same pool to prohibit sibling matings. Begin with random partners. In each of six sweeps, group couples at random in twos and randomly choose between the two pairings, with probabilities proportional to exp(−D/2). For a pairing, D sums wₓ(ΔX)²/Var(X) + wₚ(ΔP)²/Var(P) over its couples. The variances are current adult population variances. Weights are 0 or 0.9 for X, and 0, 0.8 or 2.4 for P. The weights are matching intensities, not spouse correlations. Pairing repeats at every generation. No new founders, mutation, unequal fertility, ancestry errors or selective enrollment enter.

## Reproduce and check

Run from `examples/wfadmix` with SNIPar installed. The scripts import `snipar.wfadmix` and require NumPy, SciPy and Numba. All genomes and outcomes are simulated. To check the packaged aggregates without running the full simulation, use `python audits/mating/verify.py`. The packaged aggregate results were generated with Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1 and Numba 0.68.1.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
d=audits/mating
w="$HOME/wfadmix-mating-results"
mkdir "$w"
python "$d/mating.py" --out "$w" --suite primary --families 4096 --reps 192 --generations 20 --seed 47051 --workers 6
python "$d/mating.py" --out "$w" --suite extended --families 4096 --reps 128 --generations 2 --seed 47051 --workers 4
python "$d/mating.py" --out "$w" --suite replication --families 8192 --reps 384 --generations 2 --seed 88271 --workers 3
python "$d/verify.py" --out "$w"
```

The [generator](mating.py) seeds each independent population using NumPy SeedSequence with master seed, architecture index, matching-rule index and zero-based replicate. Gaps, slopes and predictions are averaged equally across populations. `_mcse` is the empirical standard deviation across independent populations divided by the square root of the replicate count. RMS columns take the square root after averaging mean squares and use a delta-method Monte Carlo SE. For a difference of quantities measured on the same population, the validation files use paired differences before computing Monte Carlo uncertainty. `trio_covers_target` is coverage of the conditional target for that population's actual F1 haplotypes. The [verification code](verify.py) checks the covariance calculation against a dense kernel, exact slopes under perfect linkage, repeated-meiosis moments and consistency of the aggregate files.
