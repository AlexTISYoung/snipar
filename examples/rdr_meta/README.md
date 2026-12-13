# Running generalized relatedness disequilibrium regression at a participating cohort

Start by **screening all traits** for which your cohort can supply a well-defined phenotype. A pedigree, genotyped roster and phenotype table suffice. We propose a minimum of 5,000 distinct eligible offspring per trait and per trait-pair intersection. Each binary outcome must have at least 1,000 cases and at least one control on the corresponding roster. A person can contribute through a genotyped full sibling, a genotyped parent or both. A site with sibling pairs alone can contribute.

The scripts operate locally. Review all proposed outputs under the study's disclosure rules. Small aggregate cells and details of rare family designs can require suppression. No step uploads files or attempts to link participants across cohorts.

## 1. Prepare three tab-delimited tables

| Local file | Header fields | Who belongs in it |
|---|---|---|
| `pedigree.tsv` | `family_id child_id mother_id father_id block_id` | One row per genotyped offspring. Group biological full siblings by their two parents. Use a common block for linked families. |
| `genotyped.tsv` | `id` | Each genotyped person once, including parents and unphenotyped siblings. |
| `phenotypes.tsv` | `id`, then numeric traits and covariates | Keep the phenotype and covariates for each measured offspring. Use 0 for controls, 1 for cases and a period for missing numerical values. |

Use tabs between the field names. Use the same local IDs in every input. Only parents in the genotyped file contribute observed parental copies. Check genetic kinship, age, sex and generation when identifying biological parents. Exclude duplicate samples and resolve monozygotic twins. A half sibling cannot substitute for a full sibling. Give genotyped siblings without a phenotype a place in the pedigree. They can improve the reference for the sibling with a phenotype.

Install the [development version of snipar](https://github.com/AlexTISYoung/snipar/tree/development/audit-performance) in a clean environment using its build instructions. Check that `snipar-rdr standardize --help`, `snipar-rdr plan --help`, `snipar-rdr joint12 --help` and `snipar-rdr report --help` work. Use the same revision across the site analyses and record it. The example runs from the directory containing this guide.

### Screen the full panel

Use a file with an ID, all candidate numerical traits and the listed covariates. Supply `--traits` to restrict the candidates if other columns need to stay in the file.

```bash
snipar-rdr screen --pedigree data/pedigree.tsv --genotyped data/genotyped.tsv \
  --phenotypes data/phenotypes.tsv --covariates age age2 sex pc1 pc2 \
  --min-n 5000 --min-pair-n 5000 --min-cases 1000 --out results/screen
```

Review `traits.tsv`, `intersections.tsv`, `eligible_traits.txt` and `pairs.tsv` in `results/screen`. Check case counts and phenotype definitions. Eligibility at screening precedes the phase and IBD checks. Recheck the analysis counts before approving results. If different covariates or transformations are needed, group the traits with a common definition and repeat in separate directories.

### Inspect a particular trait

```bash
export SIB_R=0.35 SIB_IBD_SD=0.037 EFFECTIVE_MARKERS=100000
bash run_site.sh inventory STUDY EA-v1 data results/ea-inventory qualifications age age2 sex birth_year
```

Replace STUDY, the outcome code, file locations and all columns after the output directory. Each call requires a new output directory. The numerical settings illustrate study design. Substitute locally appropriate values. The first two affect the within-sibship precision approximation. The last controls the calculation for a single standardized SNP component. None changes a fitted heritability.

Review `plan.json` for complete cases and matrix sizes and `local-review.json` for a proposed return. S, D and T count offspring with zero, one and two typed parents. Measured sibling pairs can occur in all three classes. Do not add pair counts to counts of individuals. Inventory counts can fall when the map and parental-origin requirements are applied.

## 2. Define the phenotype before fitting

Fill in [the study definition](phenotype_definition.tsv). For education, use completed attainment in adults. Record how qualifications are assigned and, where justified, the country- and cohort-specific mapping to years. The Generation Scotland analysis uses the qualifications measure only. Keep qualification scales separate when they cannot be mapped defensibly. For cognition, report the test, age, administration mode and observed scores. Keep predicted values, school tests, older-age screens and qualifications separate from direct adult testing. For earnings distinguish individual labour income from household income, missing years from zero income and actual earnings from occupational proxies.

Predefine the mean model and the population in which residual variance is measured. In heterogeneous cohorts, record whether adjustments use the parents, a family estimate, or the measured offspring themselves. A child's own PC can contain part of the signal. Fit all eligible ancestries in the primary sample. Report technical performance and phenotype coverage across backgrounds at an approved level of aggregation.

### Adjust for ancestry with snipar

Keep all ancestries. Supply ancestry principal component (PC) columns, preferably representing the parents' background on common axes. If you use offspring PCs or a family predictor based on the offspring, record the choice. Both can contain transmitted genetic variation.

```bash
snipar-rdr standardize --screen results/screen \
  --pedigree data/pedigree.tsv --genotyped data/genotyped.tsv \
  --phenotypes data/phenotypes.tsv --pcs pc1 pc2 --out results/adjusted
```

Use your prespecified set of PCs both here and in the screen. The software holds out whole pedigrees in five groups. It predicts each quantitative trait's mean from the screen covariates and its residual variance from the PCs. For indicators it fits logistic regression and uses the corresponding Bernoulli variance. Review `diagnostics.tsv` and the distribution of residuals across ancestry backgrounds. Use `--center-only` in a separate directory for mean adjustment alone. Leave the raw covariates out of subsequent analyses of the adjusted file. Keep `phenotypes.tsv` beside `adjustment.json`. Both contain sensitive information.

### Choose the binary scale

The software reports the observed result and, when identified, a liability estimate for each 0/1 outcome. By default it assumes unselected participants and uses each analysis sample's case fraction. When sampling depends on the individual's case status, you can supply population prevalences. Match the case definition, ages, time window and population. Use fractions strictly between 0 and 1 and the exact local trait names. For example, if the columns are `outcome_a` and `outcome_b`, a tab-separated file could be created with

```bash
printf 'trait\tprevalence\noutcome_a\t0.12\noutcome_b\t0.08\n' > data/prevalences.tsv
```

Add `--population-prevalences data/prevalences.tsv` to `run_panel.py`, `joint12`, `snp-fit` or `snp-rg`. For one phenotype `joint12` and `snp-fit` also accept `--population-prevalence 0.12`. Unlisted binary traits use their own case fraction. The supplied-prevalence model assumes independent sampling by individual status and comparable sampling odds after applying family eligibility. Recruitment through an affected relative or joint selection on two diagnoses needs separate treatment. Use `--no-liability` to retain just the indicator-scale analysis when appropriate. Review [the worked example and assumptions](https://github.com/AlexTISYoung/snipar/blob/development/audit-performance/docs/rdr_binary.rst).

## 3. Pilot one chromosome

Use internally consistent phasing and coordinates. Start from high-quality phased genotypes. Scaffold or correct phase in genotyped parent–offspring families before calling between-family IBD. Existing parental-origin calls are useful if they name the same phased child copies throughout the interval. A label with no mapping to the two copies in the input file cannot determine a transmitted tract.

1. Infer haplotype IBD and autozygosity on a common genetic map. Start with a 2 cM minimum and retain sharing among all members of each family. Apply a common callable mask.
2. On the input phased VCF or BGEN, infer sibling sharing with SNIPar. For a new run, the [chromosome workflow](https://github.com/AlexTISYoung/snipar/tree/development/audit-performance/examples/rdr_aou) uses `SIBLING_HBD=auto`. It checks for homozygosity and for sharing unexplained by the ordinary transmission states. Use `SIBLING_HBD=1` when close parental relationships are known. Phased GRCh38 autosomes use the packaged paternal and maternal deCODE crossover maps. Keep one common map for interval lengths and masking.
3. Use the [input schema](https://github.com/AlexTISYoung/snipar/blob/development/audit-performance/docs/rdr.rst) or the [All of Us example](https://github.com/AlexTISYoung/snipar/tree/development/audit-performance/examples/rdr_aou) to create the map files. A site with precomputed IBD can enter at this step after checking the schema, copy order and mask.

**Check the reference panel.** Estimate allele frequencies and LD weights on unrelated individuals covering the study populations before splitting families into jobs. Use the same variants, build and alleles. Supply the files with `IBD_REFERENCE=.../panel@.ibd.reference.tsv.gz` in the chromosome workflow. See the [reference tutorial](https://github.com/AlexTISYoung/snipar/blob/development/audit-performance/docs/ibd_hbd.rst). This calibration concerns the sibling caller. The WGS analysis uses pooled MAF and LD bins across ancestries.

**Check the output scale.** For a family with genotyped parents, mask a parent and check the transmitted homologs against the observed transmissions. Use `PropIBD_cM` for the fraction of these transmissions shared. Two different parental homologs can carry the same ancestral segment. For GRDR, check the ancestral relationship and each child's autozygosity, then pass the mask-specific `sibling_states.tsv.gz` to the design step. The chromosome workflow writes this file. Reconcile haplotype order across programs and check the signed transmission products.
4. Place `mask.tsv`, `segments.tsv.gz`, `hbd.tsv.gz`, `origins.tsv` and `sibling_states.tsv.gz` in the pilot map directory. A missing origin file removes unsupported one-parent transmissions. A missing independent sibling-state file means the program uses the haplotype sharing file within families as well. Confirm these are intended. Do not provide a header-only file as a substitute for unmeasured autozygosity.
5. Run height first where available. The pilot is for orientation, calibration, memory and input checks. Do not combine a chromosome estimate with whole-genome results.

```bash
MAP_DIR=chr22 bash run_site.sh pilot STUDY height-v1 data results/pilot height age age2 sex
snipar-rdr balance --design results/pilot/design.sqlite --by-family-size \
  --seed 4021 --max-families 1500 --out results/pilot/balance.tsv
```

The balance diagnostic requires complete families. Inspect the mean signed sharing and its products with parental and child–parent relatedness. Review origin completeness, the measured roster and the six observed first stages locally. Do not choose a cutoff by maximizing estimated heritability.

## 4. Fit all autosomes

Use the identical phenotype coding and a genome-wide mask. Reuse a design only when the entire genotype roster, family definitions, phase, map and segment rules are unchanged.

```bash
MAP_DIR=genome bash run_site.sh genome STUDY height-v1 data results/height height age age2 sex
MAP_DIR=genome DESIGN=results/height/design.sqlite \
  bash run_site.sh genome STUDY EA-v1 data results/ea qualifications age age2 sex birth_year
```

The default pooled fit uses up to twelve components. In mixed designs the extra comparison between different complete families adjusts for midparent and offspring–midparent sharing. Check `joint12_strategy` and `working_component_diagnostics.between_trios` for the reason when it is omitted. With only one genotyped child per family use the reduced `joint12` row. For such designs dominated by trios, add `--converged-components` in the panel run. It includes the available sibling comparisons and does not require pedigree deletions. Review `ibd.estimates.tsv` with `ibd.qc.json`. The `joint12` row is the main result, `existing` combines the earlier sibling and complete-trio comparisons when available, and `joint` is a historical comparison without the contrast likelihood. With a reduced family design some components may be absent. A negative estimate can be informative and should not be truncated.

For different between-family cutoffs, first use the [cutoff example](https://github.com/AlexTISYoung/snipar/blob/development/audit-performance/examples/rdr_aou/rerun_cutoff.sh) or equivalent relationship-aware filtering. Retain HBD, sibling, co-parent and other within-family calls at 2 cM throughout. A blanket length filter on all tracts changes the design.

## 5. Add the optional marker analysis

For an array, define a common, quality-controlled marker set. For WGS use one phenotype-independent pooled reference for MAF and LD bins and keep all eligible ancestry backgrounds. Start with the [one-chromosome WGS procedure](https://github.com/AlexTISYoung/snipar/blob/development/audit-performance/examples/rdr_aou/WGS.md). The marker fit requires its separate matched diploid matrix. Use the same eligible participants, phenotype variance and IBD design as the primary fit. With heterogeneous residual variance, omit within-sibship SNP distances unless a verified family-background model is being used. Always retain the within-family IBD comparison.

Use `--ibd-anchor joint12-native --fitted-component-se --fitted-total --component-covariance phenotype` in the full marker fit. The fit estimates the covariance of the reported sums. The following example checks the full-genome marker and IBD fits before writing a local review file.

```bash
snipar-rdr report --scope genome --cohort STUDY --analysis EA-v1 --trait qualifications \
  --plan results/ea/plan.json --ibd results/ea/ibd \
  --markers results/wgs/joint --out results/ea/with-markers.json
```

Add `--marker-weights fitted` only for an overidentified marker fit for which you requested fitted score weights. By default the report reads the ordinary marker point estimates and fitted SEs. It checks the sample counts, covariates, variance, IBD estimate and SE, as well as the covariance of the genetic sums. Equal counts alone cannot verify identical sets of people. Confirm identities locally. Investigate K and Q calibration and trace uncertainty before interpreting marker components. The variance tagged by a class of measured variants can include effects of unmeasured variants.

## 6. Estimate genetic covariance and correlation

If variants that increase educational attainment also influence BMI, in which direction do their effects tend to go? To address this question we estimate the covariance of direct effects from the variation in the two phenotypes predicted by random segregation. We divide by the geometric mean of their two genetic variances. A participant with only one measurement can contribute to the single-trait analysis. The pair analysis requires both measurements and all covariates.

**Count first.** Put the local column names and agreed public codes in [trait_codes.tsv](trait_codes.tsv). The script counts the intersection for every pair of listed traits. For a two-trait inventory you can supply illustrative genetic variances, a genetic correlation and a phenotypic correlation in that order. Replace these with values appropriate for the study. The planning model assumes common LD and can be optimistic with weakly estimated genetic variances or heterogeneous LD.

```bash
EFFECTIVE_MARKERS=55000 RG_MODEL="0.08 0.20 -0.08 -0.12" \
  bash run_pairs.sh inventory STUDY chip-v1 data results/ea-bmi-counts trait_codes.tsv age age2 sex
```

Check `plan.json` for projections. The two information columns in `local-review/inventory.tsv` give the sum of products of the two families’ expected single-marker information, over eligible unordered pairs of families in this cohort. Divide by the effective number of independent markers to approximate the null information for **one variance**. The two columns describe absent and complete parental origin in one-parent families.

**Fit the pairs.** Build the marker matrices once per marker definition. Start with well-called common autosomal SNPs. For imputed genotypes, agree frequency and imputation quality thresholds before fitting. Document the input format, LD and allele-frequency reference. The example uses an existing marker bundle. It omits within-family marker distances to avoid reliance on constant conditional residual variance. Sibling genotype differences enter the scores comparing families.

```bash
MATRICES=chip.matrices TRACE_PROBES=256 RESTART=local/pair-restart \
  bash run_pairs.sh genome STUDY chip-v1 data results/ea-bmi trait_codes.tsv age age2 sex
```

- To resume an interrupted fit, use a fresh output directory with the same `RESTART`, inputs and options. See the [worked synthetic example](https://github.com/AlexTISYoung/snipar/blob/development/audit-performance/docs/rdr_correlations.rst).
- Use `PAIRS=selected.tsv` to request a subset in the fit. Specify columns `trait1` and `trait2` with the local names. With three or more selected traits, omit `RG_MODEL` in the inventory. The program groups pairs measured on the same participants.
- For a matched marker and IBD panel, supply both `DESIGN` and `GRM` as in the marker fit. `TARGET=snp_sum` then estimates the marker contribution conditional on IBD. `TARGET=total` includes the residual IBD coefficient as well. Use distinct protocol codes for each target. Both traits use a common fixed IBD equation. For total heritability of one trait use the single-trait analyses in steps 4 and 5.
- Inspect `fit/correlations.tsv`, `fit/qc.json` and any `fit/omitted.tsv` locally. If the half-probe and full-probe SEs differ materially, increase `TRACE_PROBES` and repeat with an independent `TRACE_SEED`. Use `TRACE_PROBES=0` for exact calculations on smaller designs. Check the response condition number, number of complete observations and any failed pairs.
- The requested result contains both genetic variances and their covariance in adjusted SD units, with their sampling covariance. Retain signed values even where the ratio is undefined. `MIN_N` can stop the report when any pair has fewer people than permitted locally. It does not check small cells or replace site review.

## 7. Run a reviewed panel

Use the IBD design built with HBD records and one common-SNP panel. First print the commands, then run them locally. Either `--design` or `--matrices` can be used alone.

```bash
python run_panel.py --screen results/screen --adjusted results/adjusted \
  --design design.sqlite --matrices chip.matrices --out results/panel --preview
python run_panel.py --screen results/screen --adjusted results/adjusted \
  --design design.sqlite --matrices chip.matrices --out results/panel
```

Omit a prevalence file for an unselected sample. Where applicable, add `--population-prevalences data/prevalences.tsv` to both commands. If the prespecified analysis uses raw phenotypes and linear adjustment, replace `--adjusted results/adjusted` with `--phenotypes data/phenotypes.tsv`. The panel fits IBD GRDR and common-SNP GRDR separately per trait and then calls `snp-rg` once on the selected trait pairs. It uses both within- and between-family comparisons for IBD. It uses between-family products of segregation deviations for the common-marker analyses. The single-marker-panel fit and the joint marker plus IBD fit in section 5 answer different questions.

- To narrow the list, copy selected lines from `eligible_traits.txt` to a new file for `--traits`. For `--pairs` keep the header and order of the two trait columns in the original file. Use `--no-pairs` for single traits only.
- Start with a single trait on one chromosome. The program selects the sibling solver from the number of measured contrasts, IBD density and available memory. Inspect `working_component_diagnostics.pair_evaluation.contrast_solver` in the QC file. Set `CONTRAST_SOLVER=exact` or use `run_panel.py --contrast-solver exact` to reproduce an exact fit. The site script does this automatically for a matched report with `MARKER_PREFIX`. Allow scratch space for the phase, segment and design files. Run one memory-intensive stage at a time. The software’s buffer sizes cover named arrays only.
- Review `final_counts.tsv` and resolve any flags before including a trait or pair. Recheck the case and control counts on the actual analysis rosters. Review `index.tsv`, the individual QC files, `pair-results/correlations.tsv` and `completed.json`. An interrupted analysis has no completion record. The screen and panel directories contain local trait names and are for use within your site. Use the reporting commands in sections 4–6 to prepare summaries.

## 8. Review the proposed return

The reporting commands default to the observed scale. For an eligible 0/1 result, `report --include-liability` adds the IBD and matched marker estimates on the liability scale. For pairs, `snp-rg-report --liability` produces a separate summary using the transformed signed coefficients and their sampling covariance. Assign this a distinct protocol code. The meta-analysis checks that each shared trait uses the same scale. Inspect the fitted and reported scales before release.

If using the shell scripts, set `PHENOTYPES=results/adjusted/phenotypes.tsv` and omit the trailing covariates for the adjusted panel. Set `POPULATION_PREVALENCES=data/prevalences.tsv` if needed, or `POPULATION_PREVALENCE=0.12` for a single outcome in `run_site.sh`. Use `REPORT_LIABILITY=1` for a converted report or `NO_LIABILITY=1` to suppress the conversion entirely.

- Check the inventory, number measured by parental status, number of contributing sibling pairs, origin support and phenotype definition. Keep pilot and genome-wide results distinct.
- When approved, the requested return consists of the aggregate summary (`local-review.json` for one trait or the two files in `local-review/` for pairs) and completed phenotype definition. Review all counts for local release rules. A site can omit or combine sensitive cells and describe the change.
- Keep participant lists, pedigree files, IBD files, genotype and phenotype records, logs and all intermediate matrices at the site. Traceback paths and local trait labels have no place in the shared summary.
- Identify potentially overlapping studies, releases and published estimates. We will include one independent estimate per cohort and phenotype. Where overlap cannot be ruled out, choose one analysis. For a trait pair, the coordinating centre combines the three signed coefficients by generalized least squares and calculates the genetic correlation once. The site protocol code and marker target must agree. The name of a bin alone cannot establish equivalent tagging across studies.

### Pool the genetic correlations

See the [meta-analysis documentation](https://github.com/AlexTISYoung/snipar/blob/development/audit-performance/docs/rdr_correlations.rst) for the two-column manifest of reviewed reports. For example, `snipar-rdr snp-rg-meta --sites sites.tsv --out pooled` accepts independent genome-wide studies. Evaluate heterogeneity and check the standardized covariance estimates before interpreting a pooled correlation.

### Pool the IBD estimates

For every outcome we will report the estimate under a common parameter and separate estimates from sharing within sibships and between families. A sibling estimate and a pooled estimate from the same people are dependent. Please retain the sampling covariance of the within and between estimates. The current `joint12` writes it in `*.sharing.tsv` automatically and `report` includes the signed estimates, their SEs and covariance in the reviewed JSON. No pedigree deletions are needed. Keep estimates below zero or above one.

For binary outcomes, include the second scale with `--include-liability` when the model applies. The within and between estimates can have different responses to a change in liability sharing. The software propagates both responses. Review prevalence, ascertainment and trait definitions across sites before pooling. Use one scale per analysis.

For an earlier result try `snipar-rdr sharing-test --ibd results/ibd --out results/recovered`. If the original score covariance is absent, also supply the original `--design` and `--phenotypes` and the trio file if used. Add `--sharing results/recovered.sharing.json` to the local `report` command. Keep this replay file and the original QC at the site.

The coordinating analyst prepares a two-column tab-separated file. Each row pairs the agreed cohort code with the path to the approved genome-wide report. A cohort can contribute one report per outcome. For two or more outcomes add `--panel`. Each analysis code must mean the same phenotype, adjustment and protocol across sites.

```bash
printf 'cohort\treport\nSTUDY_A\ta.json\nSTUDY_B\tb.json\n' > sites.tsv
snipar-rdr ibd-meta --sites sites.tsv --out combined
# For eligible binary traits with a reviewed liability analysis
snipar-rdr ibd-meta --sites binary_sites.tsv --scale liability --out binary_combined
```

Read `*.ibd_meta.tsv` alongside `*.ibd_meta_weights.tsv`. The `common` row pools the full GRDR estimate once per study. The `within` and `between` rows each use all independent studies with that estimate. The `paired_difference` row first subtracts the between estimate from the within estimate in each cohort providing both, then pools the differences. This keeps a change in study mix from masquerading as a difference between methods. `*.ibd_meta_matched.tsv` shows the within and between estimates on identical cohort weights, along with their difference, covariance and paired test. `*.ibd_meta.json` also gives the sampling covariance of the two separately pooled estimates. We will report heterogeneity for each row.

Published sibling-only estimates can contribute to `within` and `common`. Classify other estimates according to the comparisons actually included. Use the pooled row alone when their components cannot be separated. Resolve sample overlap before inclusion. The [worked example](https://github.com/AlexTISYoung/snipar/blob/development/audit-performance/docs/rdr_sharing.rst) gives the `--estimates` input for independent published estimates. No individual information or comparisons of families across cohorts are needed.
