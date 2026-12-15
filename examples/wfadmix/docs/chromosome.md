# Whole-chromosome family simulation from 1000 Genomes

This worked example follows known chromosome 22 transmissions through pedigree phasing, local ancestry inference and within-family regression. Each founder tract copies a phased haplotype from [1000 Genomes Phase 3 on GRCh37](https://www.internationalgenome.org/data-portal/data-collection/phase3). The families, source paths, errors and outcomes are simulated. The public genotypes supply real haplotype structure and linkage disequilibrium (LD). The [1000 Genomes publication](https://doi.org/10.1038/nature15393) describes the underlying panel.

**Main finding.** With injected phase switches, the pedigree model assigned the correct parental origin to 298,549 of 298,550 resolved child heterozygotes. The baseline ancestry caller still labeled only 75.46% of haplotype length correctly. An exploratory LD adjustment raised that figure to 92.11% on the same data, with substantial remaining boundary errors. This single run illustrates how ancestry errors can change estimated slopes even when phase is accurate.

## Reproduce the paired experiment

Use a Unix environment with the package installed, NumPy, SciPy, curl and unzip. The recorded run used arm64 macOS, Python 3.9.13, NumPy 1.21.1 and SciPy 1.7.1. The example uses the installed SNIPar command. Use a new private directory for each simulation. Allow a few GB for inputs, temporary arrays and outputs. Keep all genotypes, modeled haplotypes, individual calls and pedigrees local. Only the eight anonymous JSON summaries in `aggregate/` are distributed here.

**1. Obtain the original inputs.** These commands use the [IGSR release](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/) and the [Beagle PLINK-format genetic maps](https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/). Do not substitute a different assembly.

```sh
set -eu
umask 077
d="$HOME/chr22-example"
mkdir -p "$d"
release=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502
curl -fL --retry 3 -o "$d/chr22.vcf.gz" \
  "$release/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
curl -fL --retry 3 -o "$d/panel.tsv" \
  "$release/integrated_call_samples_v3.20130502.ALL.panel"
curl -fL --retry 3 -o "$d/map.zip" \
  https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh37.map.zip
unzip -p "$d/map.zip" plink.chr22.GRCh37.map > "$d/chr22.map"
shasum -a 256 "$d/chr22.vcf.gz" "$d/panel.tsv" "$d/chr22.map"
```

Compare these digests with `inputs_sha256` in [simulation.json](../results/chromosome/simulation.json). The VCF is a sorted, GT-only chromosome file. The PLINK map columns are chromosome, marker ID, cM and bp. The panel header includes `sample`, `pop` and `super_pop`.

**2. Draw disjoint panels, generate the families and run both phase conditions.** The options shown are the defaults.

```sh
r="$d/run"
python run.py chromosome simulate --vcf "$d/chr22.vcf.gz" \
  --panel "$d/panel.tsv" --map "$d/chr22.map" --out "$r" \
  --families 150 --refs 64 --min-bp 2900 --seed 1167 --switch-rate 2
python run.py chromosome run --out "$r" --k 2 3 4
ls "$r/aggregate"
```

**3. Inspect the stages.** For a manual replay, use this block in place of the preceding `chromosome run` command. It runs the same stages in separate processes.

```sh
python run.py chromosome train --out "$r" --k 2 3 4
cat "$r/model/diagnostics.json"
python run.py chromosome prepare-ld --out "$r"
for c in clean switch
do
  python run.py chromosome phase --out "$r" --condition "$c"
  python run.py chromosome project --out "$r" --condition "$c"
  python run.py chromosome audit --out "$r" --condition "$c"
  python run.py chromosome project --out "$r" --condition "$c" --ld
  python run.py chromosome audit --out "$r" --condition "$c" --label learn_ld
done
python run.py chromosome summarize --out "$r"
```

If model selection yields another K, keep its diagnostics. The three-way truth comparison requires three fitted components and stops on a mismatch. For a separate sensitivity run, simulate into a fresh directory with the same seed and invoke `run --k 3`. Record that K was fixed.

The private run includes `families.tsv`, `map.tsv`, a frozen `model/model.npz` and paired `clean/` and `switch/` directories. Each starts from `statistical.vcf.gz`. Inspect `phase/orientation.tsv` and `phase/phased.vcf` before calling ancestry. Baseline and LD-adjusted projections produce `calls.tsv.gz` and `ld_calls.tsv.gz` respectively. The `learn/` and `learn_ld/` directories contain `scores.tsv`, `diagnostics.json`, `fit.json` and `audit.json`. The audit combines scoring, model fitting and comparison to hidden truth. No family-level truth enters training, phase or projection.

## Data-generating design

1. **Donor split.** The [generator](../experiments/chromosome.py) samples without replacement from the panel's AFR (excluding ASW and ACB), EAS and EUR groups. A random permutation assigns the synthetic source keys A, B and C. These broad panel groupings provide source proxies. They cannot establish the true historical ancestry of each donor segment. For each source, 64 individuals supply the independent discovery panel and two further individuals per family supply the founder copies, one per parental role. The design uses 192 discovery individuals and 900 distinct family donors. No donor is reused across families or across the split. Disjoint IDs alone cannot exclude distant relatedness.
2. **Marker grid.** Of 1,102,381 distinct chromosome 22 positions, 10,145 remain after excluding duplicate positions, sites outside the map, nearby sites within 2,900 bp of a retained SNP, non-PASS or non-biallelic SNP records, incomplete phased genotypes and discovery minor allele frequencies below 5%. Linear interpolation of the map yields 74.101809 cM from bp 16,052,080 to 51,227,030. The experiment spans the accessible chromosome across 35,174,950 bp, with no extrapolation past the first or last retained marker. Nearest-marker weighting assigns half each adjacent interval to the site, including half intervals at the endpoints.
3. **Parental mosaics.** Every tenth pair shares one randomly chosen source throughout both copies. For the remaining 135 pairs draw a shared vector from Dirichlet(2, 2, 2), then independent parental mixtures conditional on that vector with parameters 8 times the shared vector plus 0.4 per source. On each parental copy, draw an initial source and redraw from the parent's mixture across d Morgans with probability 1 − exp(−8d). A redraw may retain the current source. Take the allele from that parent's corresponding phased donor homolog in the current source. Returning to a source reuses the same homolog within that parent. This is an approximation to historical mixing with locally preserved LD.
4. **Meiosis and observation.** Independently start each gamete on a random homolog and change homolog at the parity of Poisson(d) crossovers per interval. Store the actual transmitted labels and observed heterozygosity privately. Randomize the known maternal/paternal role of the first parent. Observe 50 trios and 50 duos with one child each, plus 25 sibling pairs and 25 three-child sibships without parents. There are 375 people in total, including 225 children from 150 nuclear families.
5. **Outcome.** For each child use 8 times its true A fraction minus 5 times its true B fraction, plus a family intercept and independent normal noise with SD 0.55. The intercept includes normal noise with SD 0.65 and 0.8 times the sum of parental A fractions minus 0.4 times the sum of parental B fractions. Coefficients refer to a **full fraction replacing C** in arbitrary simulated units. They say nothing about real populations. This experiment introduces correlated parental mixtures. The [assortment simulations](equilibrium.md) study repeated phenotype and ancestry assortment separately.
6. **Paired phase errors.** Randomize the initial order of each individual's two copies. Keep it constant in `clean`. In `switch`, reverse order at independent Poisson events at rate 2 per Morgan in all observed people, including parents. This produced 564 events and 562 odd-parity intervals. Both inputs retain identical unphased genotypes, transmissions, outcomes and pedigrees. This imposes known errors on copied phase. It does not estimate a statistical phaser's empirical error rate. There are no de novo mutations, genotype errors or missing alleles.

## Inference and validation

**Pedigree phase.** The [genotype-based phase model](phase.md) receives the generating switch rates of 0 and 2 per Morgan, an optimistic calibration. It orients the child only when a parent is observed. All calls use the corrected order, including maximum-posterior swaps at uncertain sites. Scoring reuses the original evidence with a 0.90 origin threshold. Siblings without genotyped parents contribute diploid differences. The phase audit uses only the 100 children with a typed parent. It counts errors against their actual inheritance at heterozygous sites.

| Input | Resolved / heterozygotes | Correct among resolved | Errors after all swaps | Adjacent heterozygote switches before → after |
|---|---:|---:|---:|---:|
| Clean | 298,793 / 298,793 | 298,793 | 0 | 0 → 0 |
| Switched | 298,550 / 298,793 | 298,549 | 57 | 144 → 62 |

The switch counts compare each child's successive heterozygotes, including uncertain assignments, across 298,693 pairs. Only one resolved site was incorrect in the switched arm. A further 56 errors were among the 243 unresolved heterozygotes. Errors can be masked by homozygosity.

**Anonymous training.** The [learner](learned.md) receives only shuffled discovery genotypes, marker coordinates and an ID list. The external reference VCF contains exactly the same genotypes and sample order. Labels stay separate. The learner used seed 625, three starts, 25 EM steps per start, 38 withheld people and 2,029 held-out sites. Mean validation log likelihoods per allele for K = 2, 3 and 4 were −0.435712, −0.422007 and −0.422202. The paired one-SE rule [selected K = 3](../results/chromosome/model.json). The fitted frequencies were refined once with the linked model. Both projections use 8 source redraws per Morgan, mixture shrinkage 0.25 and whole-chromosome single-source prior 0.20. The audit alone matches centered discovery frequency profiles by maximum total cosine similarity, yielding C2, C3, C1 in A, B, C order. Refit components may permute. The balanced discovery composition and source count search make this an easier learning problem than a cohort with weak or absent source anchors.

**Exploratory LD sensitivity.** We added this analysis after observing substantial over-fragmentation in the baseline. It keeps the fitted emissions, phase, samples, mixture estimation, transition rates and full marker grid fixed. Reproject each discovery person onto the frozen model. Within the dominant inferred component, center the phased allele indicators at every site. Normalize each site's residual vector to unit length. For each pair of nonconstant sites within both 0.25 cM and 250 kb, let r be their residual correlation and D the number of discovery copies minus the number of occupied components. Give site j weight

```text
u[j] = 1 / max(1, 1 + sum over neighbors i of (D * r[i,j]^2 - 1) / (D - 1))
```

This approximately centers the squared correlations under independence. Multiply each site's log emission by its weight in both the mosaic and constant-source arms of the decoder. The [weight summary](../results/chromosome/ld.json) gives a median of 0.217 and a sum of 2,889.79. This composite likelihood uses no known donor labels or family outcomes. The weights are a heuristic, and reported support requires independent calibration. An [exhaustive path test](../../../tests/test_wfadmix_chromosome.py) checks posterior probabilities against all 729 paths for three sites, two copies and three states, including the single-source branch. Unit weights reproduce ordinary decoding.

**Ancestry accuracy.** Compare hard calls to the simulated source of each of 750 ordered copies, after carrying the true labels through the input switches and the recorded pedigree swaps. Accuracy weights physical coverage equally across copies. Fraction RMSE averages squared errors in diploid chromosome fractions across people and sources. A boundary is a change between adjacent markers on one ordered copy. Match truth and predictions one-to-one in order within 0.1 cM. Residual phase swaps can change the target boundaries between arms.

| Calls | Accuracy by bp | Fraction RMSE | Called / true boundaries | Boundary F1 | Entirely correct single-source people |
|---|---:|---:|---:|---:|---:|
| [Clean](../results/chromosome/clean.json) | 75.55% | 0.12090 | 36,317 / 2,191 | 0.043 | 0 / 44 |
| [Switched](../results/chromosome/switch.json) | 75.46% | 0.12081 | 36,524 / 2,805 | 0.051 | 0 / 44 |
| [Clean, LD sensitivity](../results/chromosome/clean_ld.json) | 92.34% | 0.04981 | 5,292 / 2,191 | 0.190 | 8 / 44 |
| [Switched, LD sensitivity](../results/chromosome/switch_ld.json) | 92.11% | 0.05006 | 5,603 / 2,805 | 0.197 | 8 / 44 |

For switched inputs, 87.22% of baseline haplotype length had reported confidence ≥0.90, yet only 79.16% of this length was correct. Those values became 90.05% and 95.64% in the LD sensitivity. Even the latter left most truly single-source people with at least one incorrect call. High aggregate accuracy alone does not validate short tracts or establish reliable classification of nonadmixed individuals.

## Within-family results

The [estimator](estimator.md) pools child-minus-midparent contrasts in trios, observed gamete minus half the genotyped parent's fraction in duos, and family-demeaned sibling fractions. The observed gamete is on the diploid scale and sums to half. The oracle uses all true transmission scores. Inferred models allow all LAI confidence levels and require 95% coverage. Unresolved duo sites with differing child labels are omitted for both the parental and gamete score. All four fits retained the same children and families.

| Input and design | Families / children | A replacing C | B replacing C |
|---|---:|---:|---:|
| Generating value | — | 8.000 | −5.000 |
| True transmissions, pooled | 150 / 225 | 6.658 (0.896) | −4.686 (1.051) |
| Clean, pooled | 150 / 225 | 7.088 (1.431) | −10.235 (2.275) |
| Switched, pooled | 150 / 225 | 7.119 (1.430) | −10.153 (2.266) |
| Clean LD sensitivity, pooled | 150 / 225 | 6.350 (0.967) | −5.566 (1.262) |
| Switched LD sensitivity, pooled | 150 / 225 | 6.323 (0.969) | −5.653 (1.295) |
| Switched LD sensitivity, trios | 50 / 50 | 6.027 (2.179) | −3.641 (2.486) |
| Switched LD sensitivity, duos | 50 / 50 | 3.613 (5.928) | −5.300 (5.818) |
| Switched LD sensitivity, siblings only | 50 / 125 | 6.902 (0.566) | −7.269 (0.960) |

Each slope and family-cluster SE in parentheses uses outcome units per full fraction. All JSON audits include design-specific results for both true and inferred scores. The discrepancy between the generating and oracle values reflects sampling variation in this realization. The baseline B estimate changed markedly after adjusting for LD. A single chromosome, single seed and post hoc adjustment cannot establish general bias, interval coverage or a preferred cohort method. Replicate across draws, chromosomes, selection rules, ancestry mixtures and independent reference populations before application.

## Compare another caller on the same families

Use `$r/reference.vcf.gz` and the headerless two-column `$r/reference.tsv` only for a labeled benchmark. For an unlabeled benchmark use `$r/discovery.vcf.gz` and derive labels independently of simulation truth. Use `$r/plink.map` and the selected condition's **corrected** `phase/phased.vcf`. Check alleles and phase against this VCF before conversion. The [FLARE converter](local_ancestry.md) supports this check. The long calls table requires tab-separated `chrom pos sample hap1 hap2 conf1 conf2`, all samples at each position in map order and copy labels in corrected GT order. Use `NA` for unavailable hard-call probabilities.

```sh
python run.py chromosome audit --out "$r" --condition switch \
  --calls "$r/switch/external.tsv.gz" --label external --sources A B C
cat "$r/switch/external/audit.json"
```

Supply the caller's three source codes in the simulated A, B, C order. Preserve a separate label for each run. External audits use the same family scoring, physical weights, truth and denominator checks. They remain in their method directories. The standard `summarize` command collects only the native comparison.

## Measured resources

The [resource report](../results/chromosome/resources.json) gives wall seconds, process CPU seconds and peak resident bytes. Simulation took 55.2 s and 261 MiB, training including K selection took 6.3 s and 233 MiB, and discovery LD weighting took 1.4 s and 246 MiB. Each was measured once for this timing table.

| Stage | Clean wall s / peak MiB | Switched wall s / peak MiB |
|---|---:|---:|
| Pedigree phase | 10.4 / 153 | 11.3 / 168 |
| Projection | 46.4 / 249 | 58.3 / 256 |
| Score and fit | 24.7 / 333 | 36.0 / 327 |
| Truth comparison | 19.7 / 274 | 17.0 / 273 |
| LD projection | 44.7 / 221 | 45.9 / 235 |
| LD score and fit | 25.2 / 346 | 25.7 / 301 |
| LD truth comparison | 13.7 / 386 | 13.5 / 438 |

Each command runs in a separate process. The audit command times scoring and truth comparison separately. Its second memory reading includes the earlier score stage's high-water mark. Wall clocks exclude interpreter startup and downloads. Peak memory uses `getrusage(RUSAGE_SELF)` with macOS bytes or Linux KiB converted to bytes. BLAS threading and concurrent jobs affect timings. This small benchmark does not establish biobank-scale throughput.
