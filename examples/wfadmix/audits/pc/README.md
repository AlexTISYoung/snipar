# Can a family PC1 test gain apparent ancestry power from single-source families?

**Yes, if the outcome tracks within-source genetic variation along PC1.** In this deliberately adverse example, the PC1 test rejected zero in 45.2% of simulated duo analyses even though the outcome's conditional mean was zero for every source path. A test using the true transmitted source fractions rejected in 4.6%. Under an independent null the corresponding rates were 5.6% and 5.7%. The two tests ask different questions. These simulations do not estimate how often this problem occurs for any particular phenotype.

## Where the score varies

One chromosome, three source pools, six equally represented family groups. Here single-source describes an imposed simulation path. Source labels describe which donor pool supplied the sequence. They do not imply genetically homogeneous populations.

| Parents' simulated sources | Families per replicate | Share of PC1 transmission variance | Fraction explained by true global source changes | Correlation with AFR change |
|---|---:|---:|---:|---:|
| AFR only | 2,000 | 1.98% | 0% | Undefined |
| EUR only | 2,000 | 1.53% | 0% | Undefined |
| EAS only | 2,000 | 0.91% | 0% | Undefined |
| EUR/EAS | 2,000 | 3.46% | 63.2% | Undefined |
| AFR/EUR | 2,000 | 36.45% | 93.5% | 0.967 |
| AFR/EAS | 2,000 | 55.67% | 95.9% | 0.979 |
| All groups | 12,000 | 100% | 89.7% | 0.929 |

The four groups with zero AFR segregation contributed **7.88%** of the variance of D = T − P/2 for PC1. Their true AFR contrasts were identically zero. A second decomposition projects D onto the expected score along the full transmitted and parental source paths using source-specific mean alleles. About 90.97% of D variance was in that path expectation and 9.03% in the within-source residual, including variation within admixed families. Global fractions alone lose information about marker weights and the positions of ancestry changes. The defined components need not add to exactly 100% in a finite simulation.

## What the tests detect

Results use outcome SD units. PC1 is scaled to a one-unit gap between the AFR reference mean and the midpoint of the EUR and EAS reference means. This is a score unit. The main true ancestry coefficient refers to a full AFR-for-EAS substitution at fixed EUR. The table gives the mean coefficient, replicate SD, mean family sandwich SE, 95% coverage of the fitted predictor's own target and the two-sided 5% rejection rate of zero over 1,000 replicates.

| Outcome | Predictor | Mean | SD | SE | Coverage | Reject zero |
|---|---|---:|---:|---:|---:|---:|
| Independent null | Duo PC1 | −0.001 | 0.173 | 0.171 | 94.4% | 5.6% |
| Independent null | Duo true AFR | 0.001 | 0.209 | 0.209 | 94.3% | 5.7% |
| Independent null | Trio PC1 | 0.005 | 0.122 | 0.121 | 94.7% | 5.3% |
| +0.60 SD per full AFR fraction | Duo PC1 | 0.526 | 0.170 | 0.167 | 94.7% | 87.0% |
| Same | Duo true AFR | 0.602 | 0.199 | 0.204 | 96.6% | 84.0% |
| Signal centered within each local source | Duo PC1 | 0.317 | 0.171 | 0.171 | 94.7% | 45.2% |
| Same | Duo true AFR | −0.002 | 0.207 | 0.209 | 95.4% | 4.6% |
| Same | Trio PC1 | 0.318 | 0.123 | 0.121 | 94.4% | 74.6% |
| Reverse parent outcome | Duo PC1 | 0.005 | 0.151 | 0.148 | 94.4% | 5.6% |

### Changing the omitted source

The same children and both parental fraction controls enter a second joint ancestry model. Holding EAS fixed, **AFR replacing EUR** yielded the following results. In the [replicate summary](calibration.tsv), `afr_for_eur` identifies this contrast and `afr` identifies the original AFR-for-EAS contrast.

| Outcome | Mean | SD | SE | Coverage | Reject zero |
|---|---:|---:|---:|---:|---:|
| Independent null | −0.007 | 0.209 | 0.209 | 94.5% | 5.5% |
| +0.60 SD per full AFR fraction | 0.593 | 0.207 | 0.204 | 94.6% | 82.0% |
| Signal centered within each local source | −0.001 | 0.207 | 0.209 | 95.7% | 4.4% |
| Fixed additive signal with equal full-source means | 0.077 | 0.201 | 0.209 | 95.8% | 5.5% |

### Which families contribute

The centered-signal duo PC1 rejection rate reached **99.8% in single-source families alone**, 32.7% in EUR/EAS, and 9.4% in AFR-admixed families. Under the true AFR effect these groups gave 5.6%, 5.8% and 91.3% respectively. In the latter scenario the zero-AFR-variation groups diluted PC1 power from 91.3% to 87.0%. The PC slope target was 0.528, so its coverage should not be read as coverage of the 0.60 ancestry effect. Monte Carlo uncertainty is about 0.7 percentage points near a 5% rate and at most 1.6 points. The same families contribute to several comparisons.

The reverse regression uses parent outcome on T controlling for P, algebraically equivalent to D controlling for P. Its independent null conditional on P holds even when the parent's phenotype tracks their own PC strongly. Expressed per parental PC SD (0.3921 on the chosen scale), its mean coefficient was 0.0020 and mean SE 0.0582. This is a falsification check for transmission problems. A clean result cannot establish that a child PC association measures an ancestry effect.

## Design and limits

1. The existing chromosome 22 simulation input was prepared from the [1000 Genomes Phase 3 data](https://www.internationalgenome.org/category/phase-3/), GRCh37, seed 1167. The retained 10,145 SNPs cover 35.17 Mb and 74.10 cM. The discovery MAF cutoff was 5%, spacing at least 2,900 bp. Discovery contained 64 diploid donors per group, disjoint from 300 simulated-parent donors per group. The AFR pool excludes ASW and ACB. Marker labels and three source frequencies were checked against the discovery VCF. A single external PCA on standardized discovery dosages explained 13.21% on PC1 and 5.93% on PC2. No family genotype or outcome entered this PCA.
2. With V the leading right singular vector of the standardized person-by-marker matrix and p the discovery ALT frequency, raw w = V / √[M 2p(1−p)]. The full score P uses g−2p and transmitted T uses h−p. Divide both by the signed discovery mean gap, yielding reference means 0.667, −0.219 and −0.448 for AFR, EUR and EAS. The corresponding held-out means are 0.641, −0.218 and −0.432. Even the two non-AFR sources differ. True sources use physical midpoint weights over the retained interval and a haplotype contributes half its fraction.
3. Within each stratum, generate 100,000 parental diploid genomes and complementary gamete pairs from the fixed held-out pools. Choose a diploid donor per source with random homolog order. Mixed parents have a Uniform(0.2,0.8) mixing parameter. Each copy independently redraws source at rate eight per Morgan. Keep parents with each named source spanning 5–95% of the two copies. Recombine the two copies at Poisson rate one per Morgan. Single-source parents follow one pool throughout. For each child draw independent parents with replacement within a stratum and independently randomize the sign of each complementary transmission. One child per family, error-free phase and source origin. The benchmark conditions on these finite empirical pools, with donor reuse. The 12,000 families are simulated draws, not that many distinct observed pedigrees. No LAI performance or genome-wide scaling is assumed.
4. Independent Gaussian noise sets each outcome to unit variance across the balanced sample. The null uses noise alone. The ancestry outcome adds 0.60 times the child's true AFR fraction. The reverse parent outcome adds 0.5 per parental PC SD. The two genetic stress tests each give their signal 4% of pooled child variance. For held-out haplotypes let μ be the three-by-marker matrix of source frequencies, C the equally weighted within-source covariance matrix, and F the two differences between rows of μ and the EAS row. Use the fixed allele effect vector b proportional to the projection of Cw onto the null space of F. This deliberately maximizes within-source covariance with PC1 at fixed effect norm subject to equal whole-source genetic means.
5. The stronger negative control sums b times each allele minus its **own local source mean**. Its conditional mean vanishes along every source path in the generating distribution. This stress test depends on true local labels. The companion fixed additive control uses only a common centering vector. Its three full-source means agree to numerical precision, but local effects differ. It yielded 67.3% PC rejection and 7.4% true AFR rejection, with respective transmission targets 0.412 and 0.127. Local effects can have different segregation weights even if their full-source sums cancel.
6. Duo regressions control for the observed parent's full score. For true AFR, fit two source fractions jointly with both parental fractions, omitting EAS or EUR as indicated. Trio PC regressions use both parent scores and the sum of their two transmission deviations. An intercept is included. The family sandwich uses the G/(G−1) correction and t critical values with G−1 degrees of freedom. Targets use complementary-gamete second moments in the frozen simulated pools. The centered control's finite-pool true AFR target was −0.00053. Coverage conditions on the fixed training panel, founder library and effects. Further validation would require independent reference panels, additional chromosomes, realistic phenotypes and inferred tracts.

## Reproduce

Run from `examples/wfadmix` with NumPy and SciPy. Complete the [shared chr22 input step](../README.md#shared-chromosome-22-inputs) first. Set `r` to that run directory. No ancestry caller is needed. The script writes aggregate summaries only. The full run uses 100,000 simulated parents per group and 1,000 replicates. Use a fresh output folder.

```sh
umask 077
r="${r:-$HOME/chr22-example/run}"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python audits/pc/diagnostic.py \
  --root "$r" --out "$HOME/chr22-pc-results"
```

[Code](diagnostic.py) · [Variance and scale checks](variance.json) · [All regression results](calibration.tsv)
