# Direct heritability from AoU whole-genome sequence

This example uses a quantitative trait. For a 0/1 endpoint, first follow the [phenotype adjustment and prevalence example](../../docs/rdr_binary.rst). Pass the same adjusted outcome and prevalence settings to the direct `joint12` and `snp-fit` commands. The `rerun_cutoff.sh` and `wgs_fit.sh` wrappers accept `POPULATION_PREVALENCE=0.12`, `POPULATION_PREVALENCES=prevalences.tsv` or `NO_LIABILITY=1`. Use the fitted liability covariance for sums on that scale.

Fit the same height phenotype three ways on the same family roster: segment IBD alone, eight WGS SNP kernels, and the eight kernels jointly with residual IBD. A family contributes through its observed transmissions. Within each bin the genetic kernel uses standardized child allele counts and the transmission kernel uses the corresponding deviations from parental expectation or the sibling mean. All included kernels enter the response of every score. The joint total is the sum of the eight direct variance fractions and the residual IBD fraction. Residual IBD can tag unmeasured variation at any frequency. [Estimator and assumptions](../../docs/rdr_snp.rst)

1. **Use all eligible ancestry backgrounds for the primary analysis, including admixed families.** Freeze one family roster, height file, phenotype scale, covariates on shared ancestry-PC axes, callable mask, GRCh38 map and between-family cutoff. Keep genotyped relatives used to recover transmissions even when they lack a measured phenotype. The one-chromosome pilot uses this same roster. Record PC source, exclusions, and measured and genotyped counts by family design and ancestry background. The primary slope describes tagged variance on the pooled phenotype scale, with contributions weighted by the segregation information in the sample.
2. Within Workbench extract directly called autosomal SNP GTs from the phased v9 release in family members, including unmeasured genotyped relatives. Split multiallelic records, keep biallelic SNPs passing variant QC and high-quality diploid calls, set failing genotypes missing, remove duplicate alleles, and use stable, matching build/chromosome/position/REF/ALT IDs throughout. Use identical sample columns per chromosome. This implementation covers SNVs. The UKB study also included short indels. [Wainschtein et al., Methods](https://www.nature.com/articles/s41586-025-09720-6)
   SNIPAR can read the existing family VCF directly, including BGZF, single-dot missing calls and records with extra FORMAT fields such as `GT:DP` or `GT:AD:DP:GQ:PL:PS`. There is no need to strip fields or rewrite files for speed. The [shared VCF reader](../../docs/file_formats.rst) uses GT and does not impose a per-call DP or GQ threshold. Apply the study's chosen call filters separately. Automatic inference can use temporary genotype files on local scratch.

3. Establish the copy order for **the WGS genotypes**. The driver expects phased GT in the same child copy order as the origin intervals. Either apply the family phase corrections to the WGS haplotypes or translate the intervals into the original WGS phase using shared heterozygous anchors and split at supported switches. Mask ambiguous spans and phase-set boundaries. Supply those validated intervals via `WGS_ORIGINS`. Test concordance and coverage by ancestry and MAF in held-out-parent trios. A lookup of an origin label from a corrected array scaffold alone cannot establish the WGS copy order at a newly sequenced site.
   For an immediately runnable conservative alternative using the original WGS copy order, set `PHASE_SCAFFOLD_LIST` to a one-path-per-line list of the corresponding `shards/chrN/chrN.family.vcf.gz` files in chromosome order, and unset `WGS_ORIGINS`. The pipeline reads the corrected scaffold separately and uses its called copies only at shared, concordant sites on supported intervals. All direct WGS calls still contribute to K, and trio deviations and sibling differences can contribute throughout. Expect reduced one-parent transmission information in rare bins. Compare supported duo family-loci per bin when validating extended WGS phase.
4. Prepare one coordinate-sorted BED/BIM/FAM per chromosome from a QCed, unrelated, phenotype-independent pooled AoU reference spanning the ancestry backgrounds of the primary roster with those same variant IDs. Include every eligible SNP on each chromosome for LD. The reference script computes MAF and the sum of dosage correlations squared in a 1 Mb window centered on each retained SNP (including self), using mean imputation for missing calls. It retains reference MAF >0.0001 and call rate ≥0.99. The paper used frequencies from its larger European-ancestry panel and LD from unrelated individuals. For the primary fit both use the same pooled unrelated reference. Record its ancestry composition. Pooled allele correlations can include differences in allele frequencies between ancestry groups. Size it for adequate minor allele counts and report allele count distributions in the reference and study families. Parallelize by chromosome and benchmark a region first.

```bash
for c in {1..22}; do
  python examples/rdr_aou/wgs_ld_reference.py "reference/chr$c.bed" > "reference/chr$c.tsv" || exit
done
awk 'FNR==1 && NR!=1 {next} {print}' reference/chr{1..22}.tsv > maf_ld.tsv
```

5. **Pilot one chromosome, then run all 22 autosomes.** List the oriented family VCF paths, one per line, in chromosome order in `vcfs.txt`. Use the matched IBD fit directory and the same map that defined its cM intervals. In the fifth argument to `wgs_ldms.sh`, pass `default` for the bundled GRCh38 deCODE map, a genome-wide four-column PLINK file (chromosome, marker ID, cM, bp), or a pattern such as `maps/chr@.txt` for files with `pposition gposition` columns (bp, cM). The kernel command splits reference MAF at 0.1%, 1% and 10%, then splits each frequency band at its genome-wide median LD. It standardizes dosages using the genotype columns in the analysis VCF. Bins are fixed before using height. Inspect all eight retained marker counts, informative transmissions and callable coverage.

```bash
export WGS_ORIGINS=/workspace/phase/origins_in_wgs_copy_order.tsv
# One chromosome of WGS and IBD, same all-ancestry families, pooled genome-wide bins.
bash examples/rdr_aou/wgs_chromosome_pilot.sh "$run" chr22 3 /workspace/wgs/chr22.vcf.gz \
  maf_ld.tsv /workspace/results/height_pilot_chr22 "$run/inputs/phenotypes.tsv" y age male pc{1..10}

# Genome-wide primary fit. Use the same pooled annotation, covariates and cutoff.
bash examples/rdr_aou/wgs_ldms.sh "$run" "$run/matched_3" vcfs.txt maf_ld.tsv \
  default /workspace/results/wgs_height "$run/inputs/phenotypes.tsv" \
  y age male pc{1..10}
```

The pilot uses the indicated chromosome's saved hap-IBD, HBD, origins, sibling calls and map, and links the complete primary pedigree and genotype roster. Supply a WGS VCF containing the same family sample columns as its genome-wide counterpart. To use the separate corrected scaffold, set `PHASE_SCAFFOLD_LIST` as in step 3; the pilot selects its chromosome's corrected scaffold from the saved run. Pass the pooled **genome-wide** annotation even for the pilot so the LD medians and bin labels stay fixed. Record wall time, peak memory, bin counts and supported parental-origin fractions by MAF and ancestry. Compare retained IDs with the planned primary roster. A one-chromosome estimate serves as a workflow check; report the genome-wide estimate for height.

6. **Check the matched analysis.** The primary driver fits one set of equations on a complete-case roster. It also solves the reduced sequence-only equations from those same products. The diploid matrix is prepared on demand from the matching cutoff. For the IBD equation we carry over the phenotype's pooled GRDR score (`--ibd-anchor joint12-native`), including the converged sibling contrast. This preserves the relative weight of the sibling difference and sum. Set `WGS_IBD_ANCHOR=joint12` to reproduce the fixed pilot. The IBD-only estimate always uses the ordinary phenotype-specific weights.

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
COMPONENT_SE_PROBES=512 bash examples/rdr_aou/wgs_fit.sh "$run/matched_3" \
  /workspace/results/wgs_height/kernels /workspace/results/height_more_probes \
  "$run/inputs/phenotypes.tsv" y age male pc{1..10}
```

### Resources and optional randomized pilot

At 34,878 **genotyped** offspring, eight pairs of float32 matrices occupy 77.9 GB in decimal units. One dense double matrix at 34,878 **measured** offspring needs 9.73 GB. These counts can differ. Inspect `plan.json` for the actual roster, budget scratch for SQLite and the markers, and measure peak memory. The defaults choose the marker-update buffers, sparse carrier updates and tile and trace workspaces from the family counts, marker settings and available memory. The environment variables `SNP_BUFFER_MIB`, `SPARSE_UPDATES`, `SNP_TILE_MIB` and `SNP_PROBE_MIB` allow overrides. The tiled fit reads family blocks and does not write a dense score per bin. Its tile budget excludes the IBD input, the weighted IBD matrix, dense sibling-contrast and trio workspaces, genotype buffers and trace vectors.

For an experimental pilot add `RHE_PILOT_ONLY=1` before either WGS driver command. Choose a new empty output path for each run. This reads the marker data twice and applies the IBD score as an operator. It writes `randomized/estimates.tsv` and `randomized/fitted_components.tsv` without creating the 16 SNP matrices. For a one-scan check with working SEs, set `RHE_FITTED_SE=0`. Repeat with a different `RHE_SEED` and increase `RHE_PROBES` if `numerical_se` is material compared with the sampling SE. Change the fitted trace seed separately to confirm SE stability. Check the estimates and SEs against the exact one-chromosome fit before considering any large-scale use. The default still evaluates all marker cross-products exactly. See the [derivation, checks and limitations](../../docs/rdr_randomized.rst).

### Synthetic integration check

On the 22-autosome Workbench fixture there were 120 genotyped offspring and 95 measured offspring. The matched-cutoff driver retained the same 8,563 within-family haplotype segments in all three designs. It retained 5,406, 5,205 and 4,991 cross-family records at 2, 3 and 4 cM. The paired driver fitted both models using eight bins on the 95 measured children with no deletion refits. The fixture used assigned frequency-band labels to exercise all eight kernels. It tests input alignment, fitting and uncertainty output. It supplies no evidence about rare-variant accuracy, interval coverage or runtime at AoU scale.

### Working-SE calibration in the 9,518-offspring simulations

In 16 matched gene drops (48 phenotypes per architecture), fitting the component covariance increased coverage of the joint rare interval from 85.0% to 94.0% when observed rare alleles generated the trait’s genetic variance. With half the genetic variance from observed common sites and half from withheld rare sites, common-component coverage increased from 88.9% to 95.7%. When every causal variant was withheld, the rare interval covered its tagged target in 93.2% of draws in each of two architectures. Common-component coverage ranged from 94.9% to 96.5% across the four architectures. These results are for the joint model and the six-bin simulation design. These simulations used the original fixed IBD pilot with distances. They do not establish coverage in AoU. The original joint-total working intervals covered 95.4–96.1%.

In a separate eight-bin experiment with 10,000 offspring including 3,000 from admixed families, the pooled fit had lower sampling variance for both tagged SNP fractions than fitting each ancestry group separately and averaging by participant count. Total heritability had similar sampling variance. Pooled rare-component interval coverage was 91.1% when every causal site was withheld and 93.4% when half the genetic variance came from observed common sites. Report the fitted component intervals as approximate.
