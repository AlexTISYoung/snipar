# Direct heritability from AoU whole-genome sequence

This example uses a quantitative trait. For a 0/1 endpoint, first follow the [phenotype adjustment and prevalence example](../../docs/rdr_binary.rst). Pass the same adjusted outcome and prevalence settings to the direct `joint12` and `snp-fit` commands. The `rerun_cutoff.sh` and `wgs_fit.sh` wrappers accept `POPULATION_PREVALENCE=0.12`, `POPULATION_PREVALENCES=prevalences.tsv` or `NO_LIABILITY=1`. Use the fitted liability covariance for sums on that scale.

Fit height on the same family roster using segment IBD alone, eight WGS SNP kernels alone, and all eight kernels jointly with residual IBD. A family contributes through its observed transmissions. Within each bin the genetic kernel uses standardized child allele counts and the transmission kernel uses the corresponding deviations from parental expectation or the sibling mean. All included kernels enter the response of every score. The joint total is the sum of the eight direct variance fractions and the residual IBD fraction. Residual IBD can tag unmeasured variation at any frequency. [Estimator and assumptions](../../docs/rdr_snp.rst)

The WGS drivers calculate minor allele frequency (MAF) in the full genotyped family sample and estimate dosage LD in a **random subset of up to 20,000 offspring**. No external SNP annotation or unrelated LD panel is needed. The optional calibration of the sibling IBD caller is a separate step. If updating a previous analysis, keep the matched IBD inputs, remove the MAF/LD table argument, unset `WGS_REFERENCE_WEIGHTS` and `DUO_HET_BELOW`, and build new WGS matrices in a fresh directory. Refitting old matrices preserves their old bin assignments.

### Prepare the families and WGS calls

1. **Use all eligible ancestry backgrounds for the primary analysis, including admixed families.** Freeze one family roster, height file, phenotype scale, covariates on shared ancestry-PC axes, callable mask, GRCh38 map and between-family cutoff. Keep genotyped relatives used to recover transmissions even when they lack a measured phenotype. The one-chromosome pilot uses this same roster. Record PC source, exclusions, and measured and genotyped counts by family design and ancestry background. The primary slope describes tagged variance on the pooled phenotype scale, with contributions weighted by the segregation information in the sample.
2. Within Workbench extract directly called autosomal SNP GTs from the phased v9 release in family members, including unmeasured genotyped relatives. Split multiallelic records, keep biallelic SNPs passing variant QC and high-quality diploid calls, set failing genotypes missing, remove duplicate alleles, and use stable, matching build/chromosome/position/REF/ALT IDs throughout. Use identical sample columns per chromosome. This implementation covers SNVs. The UKB study also included short indels. [Wainschtein et al., Methods](https://www.nature.com/articles/s41586-025-09720-6)
   SNIPAR can read the existing family VCF directly, including BGZF, single-dot missing calls and records with extra FORMAT fields such as `GT:DP` or `GT:AD:DP:GQ:PL:PS`. There is no need to strip fields or rewrite files for speed. The [shared VCF reader](../../docs/file_formats.rst) uses GT and does not impose a per-call DP or GQ threshold. Apply the study's chosen call filters separately. Automatic inference can use temporary genotype files on local scratch.

3. Establish the copy order for **the WGS genotypes**. The driver expects phased GT in the same child copy order as the origin intervals. Either apply the family phase corrections to the WGS haplotypes or translate the intervals into the original WGS phase using shared heterozygous anchors and split at supported switches. Mask ambiguous spans and phase-set boundaries. Supply those validated intervals via `WGS_ORIGINS`. Test concordance and coverage by ancestry and MAF in held-out-parent trios. A lookup of an origin label from a corrected array scaffold alone cannot establish the WGS copy order at a newly sequenced site.
   For an immediately runnable conservative alternative using the original WGS copy order, set `PHASE_SCAFFOLD_LIST` to a one-path-per-line list of the corresponding `shards/chrN/chrN.family.vcf.gz` files in chromosome order, and unset `WGS_ORIGINS`. The pipeline reads the corrected scaffold separately and uses its called copies only at shared, concordant sites on supported intervals. All direct WGS calls still contribute to K, and trio deviations and sibling differences can contribute throughout. Expect reduced one-parent transmission information in rare bins. Compare supported duo family-loci per bin when validating extended WGS phase.

### How the eight WGS bins are defined

The drivers pass `--study-ld --ld-sample-size 20000 --ld-seed 87131 --maf-breaks .001 .01 .10 --min-maf 0.0001 --min-call-rate .99 --transmission-qc`. Keep each chromosome together and sort records by position. The program applies the callable mask, requires at least 99% called genotypes and estimates MAF from all called alleles in the family VCF columns. Relatives count individually. These frequencies describe the genotyped sample and can differ from population frequencies when family sizes or ancestry proportions differ.

Only the low/high LD split uses a subsample. SNIPar shuffles the eligible offspring, keeps the first child per pedigree block and takes up to 20,000. If fewer blocks are available, each contributes one child. It uses the same people across chromosomes. Keep connected pedigrees together in `block_id`. This limits close relatives in the panel without an additional KING run. Sampling takes place before checking for a measured phenotype. Unmeasured relatives still contribute to frequencies and transmission contrasts.

The existing packed LD routines sum sample-size-corrected squared dosage correlations over **500 kb on either side** of each SNP. Each pair uses jointly called samples. The score includes the SNP itself. Dosage LD uses no phase information. During the same pass SNIPar saves the calls and resolved transmissions needed to construct the matrices for every eligible family. The LD sample size does not reduce the GRDR sample size.

The frequency bands are 0.01% to <0.1%, 0.1% to <1%, 1% to <10% and 10% to 50%. Each is split at the median of supported scores in that band, with ties in LD-low. A SNP with constant dosage or fewer than three calls in the LD panel has no score. It contributes to neither the neighbouring scores nor the median and is placed in LD-low by convention. **An unsupported SNP provides no evidence of low LD.**

Use the same seed and cap for the chr22 pilot and genome-wide run. In `manifest.json`, check `study_ld.requested_size`, `study_ld.sample_size` and `study_ld.blocks`. For each MAF band, compare `unsupported` and `mac_lt5` with `variants` under `study_ld.bands`. The program flags a band if more than 5% have no LD estimate. If this happens, check the actual panel size and allele counts before scaling up. Where more pedigree blocks are available, you can increase `LD_SAMPLE_SIZE` at the same seed and repeat the pilot in a fresh directory. The full run recalculates LD medians across all autosomes.

### Use local scratch for the one-pass VCF workflow

Both scripts cache QC-passing calls by default. The median LD split requires all the scores in a band, so SNIPar assigns bins after reading the last variant. It then builds the matrices from a compressed temporary file. This preserves the full family genotypes and supported one-parent transmissions. A separate phase scaffold is read alongside the WGS genotypes. The cache contains individual-level data and disappears when the command exits. Keep all scratch on approved storage within Workbench.

* By default the cache is beside the output directory. To use another fast local volume, set `export LD_CACHE_DIR=/path/to/existing/private/scratch` before either command. No preprocessing or conversion command is needed.
* Check `study_ld.cache` in the pilot `manifest.json`. With `used=true`, multiply `bytes / variants` by the expected number of retained autosomal variants. Allow space for both the cache and the matrices during construction, plus the annotation index and other temporary files. Rare variants generally compress better than common variants.
* If scratch runs low, SNIPar warns and rereads the input. Set `LD_CACHE=0` to skip caching from the outset. After a successful build use `wgs_fit.sh` with the saved matrices for subsequent traits. Completed fits need no rerun for this optimization.

### Run one chromosome, then all 22 autosomes

Use the [mean and variance adjustment example](README.md#mean-and-variance-adjustment-in-a-mixed-ancestry-sample) to produce `height_pc_adjusted.tsv`. Use the same adjusted phenotype for the IBD-only and WGS fits. Omit the original covariates when supplying an already adjusted phenotype. For a mean-only analysis of raw height, replace `"$phen" mean_sd_adjusted` in all commands with `"$run/inputs/phenotypes.tsv" y age male pc{1..10}` or the corresponding columns of your analysis.

List the oriented family VCF paths in `vcfs.txt`, one per line in chromosome order. Use the matched IBD fit directory and the same map that defined its cM intervals. The **fourth** argument of `wgs_ldms.sh` accepts `default` for the bundled GRCh38 deCODE map, a genome-wide four-column PLINK file (chromosome, marker ID, cM, bp), or a pattern such as `maps/chr@.txt` for files with `pposition gposition` columns (bp, cM).

```bash
# Set run to the saved all-ancestry IBD run.
phen="$run/height_pc_adjusted.tsv"
# Reset any earlier LD overrides to the defaults for both runs.
export LD_SAMPLE_SIZE=20000 LD_SEED=87131
export WGS_ORIGINS=/workspace/phase/origins_in_wgs_copy_order.tsv

# One chromosome of WGS and IBD. LD medians use chr22 alone.
bash examples/rdr_aou/wgs_chromosome_pilot.sh "$run" chr22 2 /workspace/wgs/chr22.vcf.gz \
  /workspace/results/height_pilot_chr22 "$phen" mean_sd_adjusted

# Use an existing matched 2 cM IBD fit or create it once with the same phenotype.
if [[ ! -s "$run/matched_2/design.sqlite" ]]; then
  bash examples/rdr_aou/rerun_cutoff.sh "$run" 2 "$run/matched_2" "$phen" mean_sd_adjusted
fi

# Genome-wide primary fit. LD medians use all 22 chromosomes.
bash examples/rdr_aou/wgs_ldms.sh "$run" "$run/matched_2" vcfs.txt \
  default /workspace/results/wgs_height "$phen" mean_sd_adjusted
```

The pilot reuses the indicated chromosome's saved hap-IBD, HBD, origins, sibling calls and map and links the complete primary pedigree and genotype roster. Supply the same family sample columns as for the genome-wide fit. For the corrected scaffold alternative, set `PHASE_SCAFFOLD_LIST` as in step 3 and unset `WGS_ORIGINS`. The pilot selects its chromosome's scaffold from the saved run. The pilot verifies the workflow. It can assign a marker to a different LD bin from the genome-wide analysis because the medians differ. Use the genome-wide fit for inference.

### Check the matched analysis

The exact pilot writes `height_pilot_chr22/wgs/kernels/` and the full run writes `wgs_height/kernels/`. In each, check the `study_ld` field of `manifest.json` for band counts, unsupported counts and LD medians. The file `study_ld.tsv.gz` contains `variant_id`, `maf`, `ld_score`, `ld_mac` and `bin`. The minor allele count refers to the LD subsample. An undefined score is recorded as `NA`. Check all eight retained marker counts, `transmission_qc.tsv`, callable coverage and the distribution of support in each band. Record wall time, peak memory, retained family IDs and supported parental-origin fractions by MAF and ancestry. If bins are missing or poorly supported, revisit the panel and phase QC before fitting. A single chromosome can provide too little information for all eight bins.

The primary driver fits one set of equations on a complete-case roster. It also solves the reduced sequence-only equations from those same products. The diploid matrix is prepared on demand from the matching cutoff. For the IBD equation we carry over the phenotype's pooled GRDR score (`--ibd-anchor joint12-native`), including the converged nine when the measured roster supports it. In this case the squared sibling sum has its own weight, and the squared difference supplies the pilot. To update a joint analysis, rerun the marker fit on the same roster with the current native IBD equation. Reuse compatible saved SNP matrices. Set `WGS_IBD_ANCHOR=joint12` only to reproduce the fixed marker pilot. For a matched IBD-only comparison use the default `joint12` with `--contrast-solver exact`.

The primary marker scores compare transmissions across families. The IBD equation retains within-family sharing. A sibling SNP distance can reflect parental heterozygosity. If the variance of sibling differences also varies with ancestry, that marker equation can be biased. Use the available [family-background adjustment options](../../docs/rdr_snp.rst) for a prespecified secondary analysis with marker distances. Setting `DISTANCE_COVARIATES` or `VARIANCE_COVARIATES` to a space-separated list of appropriate phenotype-table columns enables this route. Include those columns in the covariates. Routine fits use no pedigree deletions.

### What to report

Read `joint.fitted_components.tsv` for the sampling SEs and approximate 95% intervals under the fitted covariance. Read the following rows together.

| Row | Interpretation |
| --- | --- |
| `rare_snp`, `common_snp` | Four bins each below and above 1% MAF, conditional on the other bins and IBD |
| `residual_ibd` | Remaining covariance assigned to IBD under the model |
| `snp_sum`, `total` | Joint marker contribution, and the sum of that contribution and residual IBD |
| `snp_only_rare`, `snp_only_common`, `snp_only` | Reduced marker model omitting the IBD kernel |
| `conditional_minus_snp_only` | Change in the fitted sum of marker contributions upon adding IBD |

Use `joint.fitted_covariance.tsv` and `joint.fitted_correlation.tsv` for uncertainty shared among these estimates. Compare `total` with `ibd_grdr_unit_scale` in `joint.estimates.tsv`. Multiply the working SE from the matched IBD-only fit by the same positive scale from `fits[0].scales.residual_ibd` in `joint.qc.json`. These two estimates use overlapping data. The ordinary output does not give a paired SE for their difference. Report the signed estimates even when an individual bin or the residual is negative. Inspect the retained marker counts, `transmission_qc.tsv`, condition number, response rank and sampling correlations. If a partition is unsupported, define a coarser partition on genotype information and refit.

We fit a nonnegative auxiliary combination of genetic, sibship and residual kernels to phenotype products for the sampling covariance. We leave the genetic point estimates unconstrained. Compare `trace_mcse` with `fitted_se` to assess numerical uncertainty in each SE. The exact driver uses 256 probes above 128 measured offspring and an exact trace on smaller rosters. To refit another trait or increase the probe count without repeating LD calculation and marker processing, use a fresh output prefix.

```bash
COMPONENT_SE_PROBES=512 bash examples/rdr_aou/wgs_fit.sh "$run/matched_2" \
  /workspace/results/wgs_height/kernels /workspace/results/height_more_probes \
  "$phen" mean_sd_adjusted
```

### Resources and optional randomized pilot

At 34,878 **genotyped** offspring, eight pairs of float32 matrices occupy 77.9 GB in decimal units. One dense double matrix at 34,878 **measured** offspring needs 9.73 GB. These counts can differ. Inspect `plan.json` for the actual roster, budget scratch for SQLite and the markers, and measure peak memory. The defaults choose the marker-update buffers, sparse carrier updates and tile and trace workspaces from the family counts, marker settings and available memory. The environment variables `SNP_BUFFER_MIB`, `SPARSE_UPDATES`, `SNP_TILE_MIB` and `SNP_PROBE_MIB` allow overrides. The tiled fit reads family blocks and does not write a dense score per bin. Its tile budget excludes the IBD input, the weighted IBD matrix, dense sibling-contrast and trio workspaces, genotype buffers and trace vectors.

For an experimental pilot add `RHE_PILOT_ONLY=1` before either WGS driver command. Choose a new empty output path for each run. This computes the same local LD annotation, then applies the IBD score as an operator during the randomized fit. The fitted SE pilot makes two passes over the cached calls after the LD scan. Budget for the cache and temporary on-disk variant tables. It writes `randomized/estimates.tsv` and `randomized/fitted_components.tsv` without creating the 16 SNP matrices. For a check with working SEs that skips the additional fitted covariance scan, set `RHE_FITTED_SE=0`. Repeat with a different `RHE_SEED` and increase `RHE_PROBES` if `numerical_se` is material compared with the sampling SE. Change the fitted trace seed separately to confirm SE stability. Check the estimates and SEs against the exact one-chromosome fit before considering any large-scale use. The default still evaluates all marker cross-products exactly. See the [derivation, checks and limitations](../../docs/rdr_randomized.rst).

### Synthetic integration check

We ran the one-chromosome driver on a synthetic VCF with 1,080 people, 648 eligible offspring and 126 measured offspring. Supplied WGS origins and a separate phase scaffold produced identical annotations and identical K and Q in all eight bins. The fixture had only 72 pedigree blocks, so LD used 72 children. Of 360 retained markers, 112 had undefined scores. The small panel deliberately illustrates why inspecting the rare bands matters. The fixture tests the interface, including missing calls, the callable mask and the low-support fallback.

On the 22-autosome Workbench fixture there were 120 genotyped offspring and 95 measured offspring. The matched-cutoff driver retained the same 8,563 within-family haplotype segments in all three designs. It retained 5,406, 5,205 and 4,991 cross-family records at 2, 3 and 4 cM. The paired driver fitted both models using eight bins on the 95 measured children with no deletion refits. The fixture used assigned frequency-band labels to exercise all eight kernels. It tests input alignment, fitting and uncertainty output. It supplies no evidence about rare-variant accuracy, interval coverage or runtime at AoU scale.

### Choosing an LD panel size

The default of 20,000 gives more support near the 0.01% MAF cutoff. At that frequency the probability of observing no minor allele in a random sample of independent diploid individuals falls from about 55% at 3,000 to 1.8% at 20,000. Even at 20,000 the expected count is only four. Check the actual counts in the pilot. This choice is based on allele sampling. The simulations below tested panels up to 5,000.

In 24 mixed-ancestry gene drops with 10,000 offspring, we compared nested LD panels of 500, 1,000, 2,000, 3,000, 4,000 and 5,000 children. Averaging over four random seeds, the share of markers below 0.1% MAF with undefined LD was 52.1%, 26.1%, 6.9%, 1.7%, 0.5% and 0.1%, respectively. At 3,000, 94.1% of all SNPs and 83.7% of the rarest SNPs had the same high/low assignment as in the nested 5,000 panel. These are measures of agreement. The simulated rarest variants were mostly near 0.07% MAF. A real WGS panel can have many more sites near the 0.01% cutoff.

We fitted the same 48 phenotype draws per architecture and drop at every panel size, using the between-family SNP equations and a fixed sibling IBD score. Moving from 5,000 to 3,000 changed the sampling variance of total heritability by less than 0.05% in both architectures. Sampling variance ratios for the rare SNP sum were 1.009 (paired 95% Monte Carlo interval 0.996–1.022) when all causal variants were withheld and 1.002 (0.990–1.013) when half the genetic variance came from withheld sites. At 3,000, the total intervals covered in 95.1% and 94.7% of draws. The rare intervals covered the tagged projection in 92.1% and 93.8%, so treat them as approximate.

The earlier matched comparison of one child from each of 5,000 families against LD from all the children's transmission contrasts gave total heritability sampling variances within 0.1% of one another. Use `--family-ld` in the underlying SNIPar commands only if deliberately reproducing the transmission LD analysis. The AoU scripts use conventional dosage LD.

### Previous calibration of the fitted uncertainty estimates

The following simulations tested uncertainty estimation and ancestry pooling under earlier binning schemes. The panel size comparison above concerns a separate choice of LD annotation.

In 16 matched gene drops (48 phenotypes per architecture), fitting the component covariance increased coverage of the joint rare interval from 85.0% to 94.0% when observed rare alleles generated the trait’s genetic variance. With half the genetic variance from observed common sites and half from withheld rare sites, common-component coverage increased from 88.9% to 95.7%. When every causal variant was withheld, the rare interval covered its tagged target in 93.2% of draws in each of two architectures. Common-component coverage ranged from 94.9% to 96.5% across the four architectures. These results are for the joint model and the six-bin simulation design. These simulations used the original fixed IBD pilot with distances. They do not establish coverage in AoU. The original joint-total working intervals covered 95.4–96.1%.

In a separate eight-bin experiment with 10,000 offspring including 3,000 from admixed families, the pooled fit had lower sampling variance for both tagged SNP fractions than fitting each ancestry group separately and averaging by participant count. Total heritability had similar sampling variance. Pooled rare-component interval coverage was 91.1% when every causal site was withheld and 93.4% when half the genetic variance came from observed common sites. Report the fitted component intervals as approximate.
