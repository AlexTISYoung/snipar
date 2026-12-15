# Should apparent low admixture trigger exclusion?

## What the experiment measures

The test separates two questions. How often do inferred ancestry calls make a single-source family look admixed? How much apparent transmission variation do those false calls add? The second question matters directly to a within-family slope. A family with a tiny nonzero label fraction can contribute almost no information. A small set of long erroneous tracts can contribute a great deal.

This controlled benchmark uses public phased haplotypes and simulated pedigrees, transmissions and phenotypes. It has no participant records from a study cohort. The chromosome design intentionally enriches rare and common mixtures and cannot set a genome-wide threshold for another data set.


## Results

**A small positive threshold removed many families but almost none of the false transmission sum of squares.** In the five EM runs, 84 of 250 nominally single-source family histories had a nonzero child-minus-midparent contrast. In 26 at least one child's absolute deviation exceeded 0.01 of the full A fraction. All 26 survived a 1% parental threshold. Only 41 single-source histories survived that screen, but these disproportionately carried the largest errors.

Each count below is out of 250 family histories in a group. The table uses FLARE hard calls and the two-child trio model. False share is the fraction of raw contrast sum of squares attributable to truly single-source families in this balanced experiment. Expected slopes at the null and alternative are in phenotype SDs per full A fraction replacing B. SD describes a 150-family draw at β = 1. True information describes the residualized sum of squares computed from truth in retained families relative to all families.

| Parent screen | Single | Low | Higher | False share | E at β = 0 | E at β = 1 | SD | True information |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| None | 250 | 250 | 250 | 1.50% | 0.0051 | 0.9874 | 0.6126 | 100.00% |
| Any positive | 86 | 237 | 250 | 1.50% | 0.0045 | 0.9860 | 0.6129 | 99.84% |
| 0.5% | 65 | 236 | 250 | 1.50% | 0.0045 | 0.9859 | 0.6130 | 99.82% |
| 1% | 41 | 225 | 250 | 1.47% | 0.0044 | 0.9861 | 0.6132 | 99.77% |
| 2% | 18 | 186 | 250 | 1.41% | 0.0041 | 0.9861 | 0.6142 | 99.44% |
| 5% | 7 | 35 | 250 | 1.21% | 0.0026 | 0.9852 | 0.6292 | 94.83% |
| 10% | 3 | 2 | 250 | 0.96% | 0.0030 | 0.9945 | 0.6365 | 93.28% |

At no exclusion the mean single-source share of the parent-adjusted sum of squares was 1.65%. The true-score slope was 1 with SD 0.617. At 5%, the inferred slope's SD rose from 0.613 to 0.629. The slope changed little. For sibling differences the no-exclusion expectation was 0.982 with SD 0.687, compared with 0.985 and 0.703 at 5%. Under the null the within-sibship mean was zero, as expected because the shared environment cancels. The regression error SD can be slightly smaller with inferred calls if errors inflate the exposure sum of squares. This does not imply more biological information.

With normalized posterior means, 248 of 250 single-source histories passed the any-positive screen and 42 passed at 1%. Even a well-calibrated probabilistic model may assign small mass to an alternative source. Treating positive mass as a binary admixture diagnosis is unreliable. A sensitivity run on seed 950 with EM off retained 9 of 50 single-source histories at 1%, compared with 5 of 50 with EM on.

**Cohort composition matters.** Holding calls fixed and giving 90% weight to single-source families, with equal weights on the low and higher groups among the remainder, the single-source share of the raw trio sum of squares increased to 21.5%. It stayed at 21.2% at a 1% cutoff and 18.0% at 5%. With only low admixture among the remaining 10%, that share rose from 67.4% to 83.4% under the 5% screen. A stringent threshold can select unusually large errors. These are arithmetic sensitivities, not estimates of any cohort's true prevalence or bias.

**Practical recommendation.** Do not use this one chromosome to choose a universal threshold. Retain the full eligible sample as a benchmark. Before examining phenotypes, estimate false transmission sums of squares on representative single-source controls, check low-mixture sensitivity, and compare alternative callers, masks and reference panels. Predefine family-level sensitivity screens from parental or independent ancestry evidence. Report lost true information in simulations and retained effective variation and family counts in the study. Reconsider the exposure or restrict interpretation if measurement error plausibly accounts for much of its within-family variation. Do not classify participants by tiny positive posteriors or select children based on their realized transmissions.

The benchmark calibrates inferred labels against the assigned donor pools. Real historical admixture within a nominal source donor, atypical donor haplotypes and ancestry-calling errors can each produce disagreement with that assignment. The results are conditional on this marker grid, one donor panel, exact input phase and this mixture design.

## Reproduce

Run the commands below from `examples/wfadmix` after installing SNIPar. The measured run used Python 3.11.2, NumPy 2.4.6, Java 21.0.13.1 and [FLARE](https://github.com/browning-lab/flare) 0.6.1 build 49250163f. The executable [distributed by its authors](https://faculty.washington.edu/browning/flare.jar) had SHA-256 `1d8a37e57a4f6f81331806a016e4e691efa93fc2a8a4db097c4cd67e1c0fb31d`. This URL can change. Check the build before comparing results. The inputs use the [1000 Genomes Phase 3 release](https://www.internationalgenome.org/data-portal/data-collection/phase3) and the [Beagle GRCh37 genetic maps](https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/). First prepare the [shared chr22 input](../README.md#shared-chromosome-22-inputs), then set `r` to its run directory.

Use a new working directory `w`. Supply the path to the checked FLARE jar in the environment variable `FLARE_JAR`. No additional phasing is needed because the simulation retains known copy order.

```sh
set -eu
umask 077
d="$PWD/audits/lai"
r="${r:-$HOME/chr22-example/run}"
w="$HOME/chr22-threshold-test"
mkdir "$w"
for i in 950 951 952 953 954
do
  run="seed$i"
  if [ "$i" = 950 ]; then run=base; fi
  python -B "$d/families.py" --root "$r" --seed "$i" --out "$w/$run" --jar "$FLARE_JAR"
done
python -B "$d/families.py" --root "$r" --seed 950 --out "$w/fixed" --em false --jar "$FLARE_JAR"
python -B "$d/thresholds.py" --out "$w/results" --folders "$w/base" "$w"/seed95* "$w/fixed"
python -B "$d/pool.py" --out "$w/results"
python -B "$d/check.py" --folder "$w/base" --out "$w/results"
```

Keep all genotype, family, ancestry and model files in private scratch space. Only the anonymous aggregate files in `results` need leave that workspace. The checked example includes no individual-level files.

## Design and assumptions

The fixed chromosome 22 panel contains 10,145 common SNPs spanning 35,174,950 bp and 74.102 cM. The 192 labeled reference people are disjoint from the family donors. There are 64 reference individuals per broad source group. The seeded panel maps A, B and C to the AFR, EUR and EAS reference pools respectively. The AFR pool excludes ASW and ACB. A and B alone generate the target chromosomes. C tests the effect of including an absent third reference group. Labels here indicate donor pool membership. They cannot establish the historical ancestry of each real donor tract.

Each repeat uses 150 distinct donor sets with two biological parents and two children per family. The 150 sets are randomly reassigned to three groups of 50, each balanced between A-major and B-major families. Each founder copy draws from the corresponding phased donor homolog on its source path. All repeats reuse the same donor sets, so the five repeats quantify sensitivity to simulated mixtures and meioses in one panel. They do not supply 750 independent human pedigrees.

- **Single source** has the same source on all four parental copies. The true contribution to the within-family sum of squares is zero.
- **Low mixture** has one minority tract on a randomly chosen parental copy. Its target length is uniform between 0.5% and 5% of the total span of all four copies. The implementation rejects draws outside that interval after marker weighting. This deliberately difficult one-tract case isolates small nonzero signals.
- **Higher mixture** has four mosaic parental copies. A minority-source draw probability is uniform from 0.25 to 0.5. Across distance d Morgans, the state is redrawn with probability 1 − exp(−8d). We retain draws with realized parental minority fraction from 0.15 to 0.5.

Each child independently receives one gamete per parent. The starting homolog is random and changes at the parity of Poisson(d) crossovers. The exact phase and lack of genotype error give favorable conditions for LAI. These runs isolate ancestry assignment and omit phasing errors. No simulation uses more than eight generations of ancestry redraws.

We called FLARE on all 600 people together, retaining every marker, with `gen=8`, `probs=true`, `em=true`, seed 2418 and two threads. A matched seed-950 sensitivity disables EM, fixing the age at eight and using the default equal weights on the three panels. The latter deliberately gives mass to the absent source C. Program settings and wall seconds are in `settings.json`. The reader checks every marker, allele, phased GT and source code. The primary estimate integrates hard allele labels by adjacent physical half-intervals. The alternative integrates each label's marginal probability after normalizing each rounded probability vector.

For each family the **parental minority fraction** is one minus the largest of the three mean parental source fractions. We predefine no exclusion, any positive fraction above numerical tolerance, and lower bounds of 0.5%, 1%, 2%, 5% and 10%. The screen is applied to the same family for both children. It uses parental scores alone, without a phenotype or realized child-transmission cutoff. FLARE fits cohort parameters jointly, so this is not an independent held-out panel. Families with two different single-source parents can have high parental minority fractions and zero within-family variation. The screen cannot replace a check of residualized variance and rank.

## Estimation

The target is the coefficient of the child's A fraction replacing B, expressed in phenotype SD units per full substitution. For trios, residualize child minus midparent on a constant and the two parental A fractions. For siblings, difference the two children. The latter comparison still uses observed parents for screening. Families without any parents would need a separate predeclared external criterion. Selecting on the same children's realized ancestry differences would change the sampling problem.

The outcome mean is β times the true child's A fraction plus 0.5 times the true midparent A fraction. The null sets β to zero and the alternative sets β to one. For each roster and β, allocate one minus the variance of this mean over all 300 offspring to independent Gaussian family and individual noise in a 30/70 split. The marginal phenotype variance is one before screening. We keep this scale for every threshold. Effects are arbitrary calibration constants.

For fixed genomes and calls, let w be the least-squares weights on the child outcomes. The exact conditional slope mean is wᵀμ. Its variance is σ²ᵤ times the sum of squared family totals of w, plus σ²ₑ times the sum of squared individual weights. We evaluate the paired difference from the same estimator using true transmissions in the same retained families. We never combine separate designs as independent observations. The validation script compares weights with direct regression and 50,000 Gaussian outcome draws per design and effect at seed 950. This checks the calculation without attributing random outcome fluctuations to ancestry errors.

- `screens.tsv` gives counts, raw transmission sums of squares, RMS errors and mean false C calls by group and repeat. The raw sibling contrast is the difference between children. The raw trio contrast is child minus midparent.
- `slopes.tsv` gives each repeat's conditional slope, bias, variance, paired difference SD, residual sums of squares and true-score estimate. The single-source share of residual sums of squares can include an effect of residualization. The raw share isolates the contribution to measured unadjusted contrast variation. Neither measure represents usable biological signal.
- `pooled.tsv` averages repeat-specific estimates. Its SD combines the mean conditional variance with the empirical variance of the five conditional means, using equal repeat probabilities. It describes one 150-family experiment. The oracle information retained is the parent-adjusted or sibling-demeaned true sum of squares after the mask relative to all families.
- `composition.tsv` is a sensitivity calculation. It changes the relative prevalence of the three groups and recomputes their shares of raw contrast sums of squares while holding the calls fixed. It is not a refit of FLARE or a forecast for any specific study. Deployment with a different reference panel or prevalence could alter the error rates themselves.


## Aggregate files

[Screening counts](screens.tsv) · [Conditional regressions](slopes.tsv) · [Pooled estimates](pooled.tsv) · [Composition sensitivity](composition.tsv) · [Caller settings](settings.json)

The `seconds` entries in the settings are machine-specific. To replay only the pooling arithmetic, copy `settings.json`, `screens.tsv` and `slopes.tsv` to a fresh directory and run `python audits/lai/pool.py --out DIRECTORY` from `examples/wfadmix`.
