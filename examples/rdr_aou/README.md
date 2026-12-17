# Estimate direct additive heritability in All of Us v9

This workflow starts with phased short-read whole genomes and estimates the heritability of adult height by pooled GRDR. The family design can also be reused for another quantitative trait. The commands below assume Bash and a current checkout of the snipar development branch.

## 1. Install the tools

From a Controlled Tier Workbench VM, clone snipar in your workspace and run the commands from the **repository root**.

```bash
git clone --branch development/audit-performance https://github.com/AlexTISYoung/snipar.git
cd snipar
python -m pip install . google-cloud-bigquery
snipar-rdr joint12 --help
python -m snipar.scripts.ibd --help
```

Install standalone duoHMM, bcftools, PLINK 2, KING and Java and place the hap-IBD jar inside the workspace. Install snipar with its compiled phased-genotype decoder. The sibling caller uses the verified pedigree and phased v9 genotypes. The haplotype-segment caller uses a copy of those genotypes refined by standalone duoHMM. Build the standalone binary from the authors’ source on the Workbench VM, or point `DUOHMM` at an installed binary. The source revision below was used in the synthetic test. It requires a C++ compiler, Boost iostreams and program_options, zlib and make.

```bash
git clone https://github.com/jaredo/duohmm.git /tmp/rdr-duohmm
git -C /tmp/rdr-duohmm checkout 95bd3958792aeaa43e9f301ead139e5691d7c165
make -C /tmp/rdr-duohmm -j4
export DUOHMM=/tmp/rdr-duohmm/bin/duohmm
```

You can set `BCFTOOLS`, `PLINK2`, `KING`, `JAVA`, `PYTHON` and `SNIPAR_RDR` to absolute executable paths. [hap-IBD](https://github.com/browning-lab/hap-ibd) · [Genetic maps](https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/) · [PLINK 2](https://www.cog-genomics.org/plink/2.0/) · [KING](https://www.kingrelatedness.com/)

## 2. Run the synthetic example

The fixture generates phased VCFs, a minimal release layout and clinical rows. It exercises the same SNP extraction, KING inference, pedigree-aware phase correction, IBD calling and origin-supported scoring and final fit as the real-data commands. Choose new local output directories.

```bash
export HAP_IBD_JAR=/workspace/resources/hap-ibd.jar
fixture="$PWD/rdr-example-fixture"
sample="$PWD/rdr-example-analysis"
python examples/rdr_aou/v9_fixture.py --out "$fixture" --bcftools "${BCFTOOLS:-bcftools}"
N_PCS=2 THREADS=2 JAVA_HEAP=1g OMOP_ROWS="$fixture/clinical.tsv" \
  bash examples/rdr_aou/run_workbench.sh "$fixture/release" "$fixture/maps.zip" "$sample"
python examples/rdr_aou/check_fixture.py --fixture "$fixture" --run "$sample" \
  --out "$sample/validation.json"
```

With phased snipar supplying sibling IBD, the full fixture ran through the height fit on 95 measured children and all 12 group deletions. Across 60 verified genotyped sibling pairs and 22 autosomes, agreement with simulated inheritance states was 99.88% by genetic distance. The mean absolute error in genome-wide sibling relatedness was 0.000390, compared with 0.000465 for hap-IBD on the same mask. All 10,236 non-sibling GRM entries, 144 HBD diagonals and 96 cross-family transmission rows matched the hap-IBD control to numerical precision. [Synthetic pipeline checks](sibling_pipeline_validation.json)

The 22-autosome fixture includes known parental transmissions and artificial changes of phase within chromosomes. In the earlier hap-IBD phase-refinement comparison, the workflow recovered the typed-parent configuration for 96 target offspring and fitted the primary analysis to 95 measured children, including 47 measured sibling dyads and all 12 group deletions. Observed dosages are checked for every genotype at the export boundary. Synthetic clinical rows replace the live BigQuery query. With 144 genotyped people and 132,000 SNPs, all 19,008,000 diploid dosages were preserved. The released-phase and family-corrected runs returned 15,459 and 13,969 IBD segment records respectively. Mean absolute errors in realized relatedness fell from 0.000475 to 0.000421 for siblings and from 0.000491 to 0.000455 for cousins. In 16 separate physically masked trios across all autosomes, chromosome-wide copy assignments using a retained-parent anchor were correct on 87.1–87.2% of informative loci before correction and above 99.99% afterward. The local interval caller was already accurate at the sites it supported. Both workflows correctly assigned all 506,737 sites they called in common. The refined workflow called six additional sites incorrectly. These figures describe the programmed switch pattern on the synthetic marker panel. [End-to-end validation](family_phase_validation.json) · [Physically masked validation](masked_phase_validation.json)

To test the bounded pilot on the same fixture, run the wrapper again with `PILOT_MAX_PEOPLE=72 PILOT_SEED=20261203 JACKKNIFE_GROUPS=4` and a fresh output directory. The same checker verifies that every selected dependency component is intact.

## 3. Run height in the workspace

Mount the authorized v9 genomic release read-only. Set `RELEASE` to the mounted directory containing `wgs/`, `microarray/` and `known_issues/`. The bucket root is `gs://vwb-aou-datasets-controlled/v9/`. Set `GOOGLE_PROJECT` or `GOOGLE_CLOUD_PROJECT` to your billing project. The distributed SQL uses Controlled Tier v9 `wb-silky-artichoke-2408.C2025Q4R6`. [All of Us data dictionaries](https://support.researchallofus.org/hc/en-us/articles/360033200232-Data-Dictionaries) · [v9 phasing release and issue 8](https://support.researchallofus.org/hc/en-us/articles/52422066751252-Incremental-Data-Change-for-Curated-Data-Repository-Version-9-Genomic-Data)

```bash
export RELEASE=/mounted/controlled/v9
export HAP_IBD_JAR=/workspace/resources/hap-ibd.jar
export GOOGLE_PROJECT=YOUR_WORKSPACE_BILLING_PROJECT
export THREADS=8 JAVA_HEAP=16g
out=/workspace/results/height-rdr-pilot
PILOT_MAX_PEOPLE=1000 PILOT_SEED=20261203 \
  bash examples/rdr_aou/run_workbench.sh "$RELEASE" "$out"
```

The two-argument form exports SNIPar's bundled sex-averaged deCODE GRCh38 map for all callers and prints a build warning. To reproduce a run with a separate GRCh38 PLINK map archive, use `bash examples/rdr_aou/run_workbench.sh "$RELEASE" "$MAP_ZIP" "$out"`. Keep the same map across pilots, full runs and cutoff comparisons. The synthetic fixture uses its own simulated map.

The example caps the pilot at 1,000 candidate **people**, counting parents and unphenotyped relatives. After release QC and phased-VCF eligibility, it connects candidates using all PC-Relate edges at kinship ≥0.10, orders complete components by a seeded hash, and takes groups that fit the cap. Isolated candidates and components larger than the cap are omitted. No component is split. Selection precedes phenotype ascertainment, VCF subsetting, KING and IBD. The pilot bounds the number of genotypes in cohort-level computation. It still scans the release kinship and scaffold inputs. Inspect `inputs/audit.json` for the selected and oversized component counts. The pilot is intended for measurement and runtime checks; the cap can alter the family-size mix.

To run the full eligible roster, invoke the same wrapper without pilot variables, in a new output directory.

```bash
unset PILOT_MAX_PEOPLE PILOT_SEED
out=/workspace/results/height-rdr-v9
bash examples/rdr_aou/run_workbench.sh "$RELEASE" "$out"
```

The wrapper performs the following steps.

1. Discover indexed phased VCF shards, array scaffold, ancestry and kinship records. Exclude flagged and issue-8 genomes. Use the first qualifying adult program height, age at measurement, recorded sex and ten ancestry PCs. Keep genotyped relatives who lack a measured outcome.
2. Screen PC-Relate at kinship 0.15 and run KING on candidate families to distinguish full siblings and parent–offspring relationships. Orient parentage using age and sex. Build dependence blocks from kinship connections at 0.10. Inspect the family roster, counts by parental configuration and largest blocks.
3. Extract the fully called, phased, biallelic SNP scaffold. Call **sibling sharing and inbreeding with phased snipar** for each verified full-sibling pair, including pairs without a typed parent. Give snipar the filtered v9 phase and observed pedigree. Its internal family phaser can use a genotyped parent. Independently, run standalone duoHMM on the same starting VCF using the observed parent–child edges. Run hap-IBD on that corrected VCF for between-family haplotype sharing and within-person homozygosity by descent (HBD). Use the same corrected copy order to label parent of origin for the between-family transmission terms.
4. Join the chromosomes on a common callable map. The `design --hbd` step writes `design.sqlite`, including the finalized sibling states, self-relatedness and additional diploid entries needed by the sibling contrast. Supply `CALLABLE_MASK` to restrict the analysis further.
5. Read **row `joint12` in `height_joint12.estimates.tsv`**. Report `h2` and `working_se`. The script fits the complete measured sample once, with zero pedigree deletions. The command name is unchanged. For a mixed sample with estimable whole-sibship and complete-trio likelihoods, the fit now combines up to nine estimates at convergence. Read `joint12_estimator`, `joint12_component_count` and `weights.joint12` in the QC JSON. The value `converged9` identifies this fit. Check `working_component_diagnostics` if a small pilot uses the one-step pool. The `existing` row combines available sibling and complete-trio estimates. The `joint` row omits the sibling-contrast likelihood and can include extra regression terms. Keep the default `--trio-score adjusted` to include the regression between distinct complete families in the [within-versus-between test](../../docs/rdr_sharing.rst). The pooled fit uses the complete-trio RDR likelihood. Leave `RUN_LEGACY_FIT` off. Its historical nine-score calculation differs from the converged nine.

The primary IBD run streams signed observations from SQLite. Both the main script and the cutoff reruns automatically pack large designs, preserving all signed and zero-relatedness comparisons at double precision. Set `PACK_PAIRS=1` to pack a small design. Use the same development version of snipar for the downstream commands. Set `PACK_PAIRS=0` if you need the older row-wise SQL format. Stored designs in that format remain readable. No standalone diploid matrix is needed. Use local scratch for the design and inspect `family_plan.json` before starting the chromosome calls. At small cM cutoffs a large fraction of pairs can have nonzero sharing. The sibling solver chooses exact or controlled Lanczos calculations from the measured roster and memory. Check `working_component_diagnostics.pair_evaluation.contrast_solver` and `trio_solver` in the QC file. A densely connected trio subset can still require substantial memory. Use `CONTRAST_SOLVER=exact` for a separate fit that must match the exact IBD operator in a joint marker run. For a later joint WGS fit, the [WGS driver](WGS.md) builds a matched diploid matrix on demand with a bounded assembly buffer.

**One SNIPar run supplies two sibling outputs.** The file ending in `.ibd.relatedness.tsv.gz` reports posterior mean sharing weighted by cM and by Mb. The wrapper also uses the local calls in `.ibd.segments.gz`. `sibling_ibd.py` maps their boundaries to cM automatically. `join_chromosomes.py` produces `joined/sibling_states.tsv.gz` for `design --sibling-states`. These intervals let GRDR restrict sharing to the common mask and account for HBD in either sibling. No second sibling inference is needed.

To inspect genotype inputs before trait fitting, set `RUN_THROUGH=segments` when invoking the wrapper. For an alternative outcome after a complete run, reuse the genotype caches. Supply unique IDs, a numeric outcome and numeric covariates in a tab-separated file. The fit uses all eligible complete cases for the denominator and rebuilds the sibling contrasts for that mask.

```bash
snipar-rdr joint12 --design "$out/design.sqlite" \
  --phenotypes /workspace/traits.tsv --trait bmi --covariates age male pc1 pc2 \
  --out "$out/bmi_joint12"
```

To update an earlier one-step fit, repeat `joint12` on the saved design and phenotype with a new prefix. Reuse the segment calls, mask and any matched diploid IBD matrix. Keep the same estimator across cutoffs. For the previous mixed-family analysis add `--one-step`. For a converged comparison retaining the two extra regressions add `--converged-kernels`. [Choosing components and checking the estimate](../../docs/rdr.rst#convergence-and-choice-of-components)

The default nine include the squared sibling sum. The partial trio regression and squared sibling difference still appear in the component output, with zero pooled weight. The sibling difference contributes to the within-family part of the sharing test. Replaying `sharing-test` alone preserves the previous pooled estimate.

If every participating nuclear family has a single genotyped offspring and only duos and complete trios contribute, read `joint12_strategy` in the QC JSON. The primary `joint12` fit then combines duo–duo, duo–trio and adjusted trio RDR scores. `joint12_raw` shows the unrestricted scores and `joint12_four` also uses the partial RDR slope. Each row has its own working and grouped standard errors. A typed sibling with a missing phenotype still contributes to the genotype design. [Design-specific derivation and bias comparison](../../docs/rdr.rst)

### Mean and variance adjustment in a mixed ancestry sample

Use a common set of ancestry axes across the eligible cohort. When constructing PCs, estimate the axes in unrelated reference individuals and project relatives onto the same axes. Family-background PCs from observed parental genotypes are useful where available. A child's own PCs, and averages across measured siblings, can contain realized transmissions. Report the choice of PC covariates and compare mean adjustment with mean and SD adjustment on the same eligible people.

For the primary all-ancestry analysis use [`snipar-rdr standardize`](../../docs/rdr_binary.rst) after [screening the panel](../rdr_meta/README.md). Include the PCs among the screen covariates. Supply the adjusted `phenotypes.tsv` with its `adjustment.json` for IBD and SNP fits. Omit the original covariates in those fits. Keep the raw indicators coded 0 for controls and 1 for cases before screening. Use `--min-n 5000 --min-cases 1000` in the screen and verify counts on each final roster. The liability output assumes an unselected cohort unless an appropriate population prevalence is supplied. Volunteer participation, differential recording of diagnoses and recruitment through relatives can all invalidate that assumption. Use `--no-liability` where the model is unsuitable.

For a single quantitative trait, the following example predicts the conditional mean and SD with whole dependency blocks held out. The mean regression uses age, sex and the PCs. A log-link regression predicts variance from squared training residuals using the PCs. The two output phenotypes use the same held-out mean and differ only in scaling.

```bash
pcs=()
for ((i=1; i<=${N_PCS:-10}; i++)); do pcs+=("pc$i"); done
python examples/rdr_aou/phenotype_scale.py --design "$out/design.sqlite" \
  --phenotypes "$out/inputs/phenotypes.tsv" --trait y \
  --mean-covariates age male "${pcs[@]}" --scale-covariates "${pcs[@]}" \
  --out "$out/height_pc_adjusted.tsv"
for trait in mean_adjusted mean_sd_adjusted; do
  snipar-rdr joint12 --design "$out/design.sqlite" \
    --phenotypes "$out/height_pc_adjusted.tsv" --trait "$trait" \
    --interval-se working --jackknife-groups 0 --out "$out/height_$trait"
done
```

For an indicator, the single-trait example also writes `<output>.adjustment.json`. Retain it beside the output and select `mean_adjusted` or `mean_sd_adjusted` for one fit. Use `--population-prevalence` for this fit if sampling requires it. The panel command preserves the original trait names and is preferable for loading several named prevalences.

Inspect held-out residual variance and predicted SDs across the PC range. The mean-and-SD fit estimates direct heritability on the standardized scale. With heterogeneous variances or genetic effects, the standardized and original-scale ratios can differ. The working SE treats the predicted mean and SD as fitted inputs. A pedigree jackknife targeting uncertainty from the entire procedure repeats the nuisance fits within each outer deletion.

In a matched simulation with common direct heritability and a twofold variance gradient, child-PC standardization gained about 3% information. With an elevenfold gradient it gained 51%. The size of the gradient and the effect of scaling should be checked in the AoU data.

### Estimate the PC contribution on the original quantitative scale

This analysis asks how much of the trait variation the transmitted PCs predict.
Start with the quantitative phenotype before PC or SD adjustment. Retain all
ancestries, including admixed participants. Reuse the existing IBD design and
diploid matrix. Score the family panel once and reuse the scores across traits.

Set `run` to the original run directory, `fit` to the directory with the matched
IBD files and `ref` to a PLINK BED prefix for unrelated reference participants
independent of all analysis families. Use a common GRCh38 biallelic SNP scaffold
with matching unique IDs and alleles after site QC and exclusion of long-range
LD regions. The example projects two PCs from a large reference panel.

```bash
o="$fit/pc"
mkdir -p "$o"
plink2 --bfile "$ref" --autosome --maf .05 --geno .01 \
  --indep-pairwise 200 50 .1 --out "$o/ld"
plink2 --bfile "$ref" --extract "$o/ld.prune.in" \
  --freq cols=chrom,ref,alt,altfreq \
  --pca allele-wts 2 approx vcols=chrom,ref,alt --seed 2026 --out "$o/p"
pgs.py "$o/axes" --robust \
  --weights "$o/p.eigenvec.allele" --plink-freq "$o/p.afreq" \
  --beta_col PC1 PC2 \
  --pedigree "$run/families.tsv" --vcf "$run/shards/chr@/chr@.vcf.gz" \
  --chr_range 1-22 --threads 8 --no-quality-filter
```

The example uses the QC-filtered phased scaffold from the chromosome workflow.
Check the shard pattern and the number of chromosomes read. Use
`--no-quality-filter` only for inputs that have already passed QC.
Check the allele matches and the coverage of both PCs.

For the optional group summary, prepare a table with columns `id` and `group`.
Include one prespecified label per measured participant. Omit `--ancestry-groups`
if there is no meaningful grouping. The group table does not select the sample.

```bash
groups=/path/to/groups.tsv
ph="$run/inputs/phenotypes.tsv"
pc1="$o/axes.PC1.pgs.txt"
pc2="$o/axes.PC2.pgs.txt"
snipar-rdr joint12 --design "$fit/design.sqlite" --grm "$fit/diploid.npz" \
  --phenotypes "$ph" --trait y --covariates age male \
  --pc-scores "$pc1" "$pc2" --min-pc-coverage .98 \
  --ancestry-groups "$groups" --out "$o/height"
```

Read `adjusted` and the paired `change` in `height.ancestry.tsv`. The
`restored` row includes variation within groups. The [group summary](../../docs/rdr.rst#how-much-variation-lies-between-group-means)
in `height.group_means.tsv` describes the variation between the predicted group
means. Do not add it to `adjusted`. Review the transmission diagnostics in
`height.qc.json`. Keep the individual scores and group labels on Workbench.

### Calibrate sibling IBD in a pilot or small cohort

By default the caller estimates allele frequencies and LD from the sibling sample it actually reads. Expect a warning with fewer than 500 full-sib groups. In a small pilot use a larger, ancestry-matched reference where possible. Within the controlled workspace select unrelated people who are outside the study families. Use the same build and the same SNP scaffold as the caller. The reference preparation step does not infer relationships.

```bash
ibd.py --make-reference --vcf /workspace/scaffold/chr@.vcf.gz \
  --reference-keep /workspace/unrelated_ids.txt --out /workspace/reference/chr@
export IBD_REFERENCE='/workspace/reference/chr@.ibd.reference.tsv.gz'
```

Set this before the pilot and use the same reference for the full run if comparing them. The builder writes A1 frequencies and inverse LD scores. The caller reports match counts, checks both alleles and drops unmatched SNPs. With supplied AF the sibling HMM applies its MAF threshold to the reference. The earlier bcftools scaffold filters and hap-IBD still use the released samples. If the pilot and full sample retain different sets of markers, compare their callable masks before comparing results. This option calibrates sibling IBD calls independently of the in-sample WGS MAF and dosage LD calculations.

### Crossover maps

For phased GRCh38 input, SNIPar uses bundled paternal and maternal deCODE crossover maps for every family. Check the father and mother columns. There is no ancestry filter. No additional map preparation is required. These curves apply to SNIPar’s own parent-of-origin and sibling inference. Standalone duoHMM, hap-IBD, the mask and length summaries continue to use one common map. PC adjustment and the AF and LD reference are separate choices.

For custom crossover curves, set `PATERNAL_MAP` and `MATERNAL_MAP` together. Use `@` for the chromosome number. Each file accepts `pposition gposition` columns (bp, cumulative cM) or four PLINK columns (chromosome, marker ID, cumulative cM, bp). Use `SIBLING_SEX_AVERAGED=1` to reproduce the earlier common transitions. See [map options](../../docs/ibd_hbd.rst#which-map-does-the-phased-caller-use).

### Sibling IBD and inbreeding

The workflow sets `SIBLING_HBD=auto` by default. A long run of homozygosity or additional sharing that ordinary sibling IBD fails to explain triggers the full model for that pair and chromosome. A match can reach one child through each parent without making either child autozygous. The log and `joined/sibling_qc.json` give counts for each reason. For the exact scan thresholds and fallback cases see [Choosing a sibling model](../../docs/ibd_hbd.rst#which-sibling-model-should-i-use).

Set `SIBLING_HBD=1` to fit the general model in every family. In either mode the workflow averages each sibling's inbreeding and the pair's total ancestral sharing over the final mask. It removes the temporary family posterior after writing the mask-specific summary. Each row of `sibling_states.tsv.gz` represents a sibling pair on one chromosome. The design and the matching GRM use the same estimates. Hap-IBD supplies between-family sharing and HBD for uncovered people. Set `SIBLING_HBD=0` to reproduce the earlier combination of ordinary sibling states and hap-IBD. Use a fresh output directory and one mode across chromosomes.

When **both parents are genotyped**, the full likelihood uses both parents and their children. It averages over parental sharing and transmission states to estimate the children's IBD and HBD. Keep the parent-of-origin checks and hap-IBD for parental and between-family comparisons. See the [release note](../../docs/sibling_release.rst) for estimates by number of genotyped parents and the limits of automatic selection.

#### Compare a completed run with joint sibling IBD and HBD

Keep the original run and restore the original AF and LD reference. The script uses the bundled crossover maps by default. To retain the common transitions of a legacy run add `--sex-averaged`. If the chromosome shards still include the filtered phased VCFs and `native_siblings/` files, run the following from the repository root. The script reads the saved map for each chromosome. It runs one chromosome at a time. It repeats native parental phasing, leaving KING, standalone duoHMM and hap-IBD results in place. The example switches an ordinary run to automatic selection. Omit `--auto-hbd` for the full model. Add `--allow-subset` to the Python command for a one-chromosome pilot.

```bash
old=results/phased
new=results/auto_hbd
python examples/rdr_aou/recall_sibling_hbd.py --run "$old" --auto-hbd --out "$new" --threads 1
snipar-rdr design --genotyped "$old/genotyped.tsv" --pedigree "$old/families.tsv" \
  --origins "$old/joined/origins.tsv" --mask "$old/joined/mask.tsv" \
  --segments "$old/joined/segments.tsv.gz" --hbd "$old/joined/hbd.tsv.gz" \
  --sibling-states "$new/sibling_states.tsv.gz" --out "$new/design.sqlite"
cov=(age male)
for ((i=1; i<=${N_PCS:-10}; i++)); do cov+=("pc$i"); done
snipar-rdr joint12 --design "$new/design.sqlite" \
  --phenotypes "$old/inputs/phenotypes.tsv" --trait y --covariates "${cov[@]}" \
  --duo-trio-denominator "${DUO_TRIO_DENOMINATOR:-qr}" \
  --interval-se working --jackknife-groups 0 --out "$new/height_joint12"
```

Use the original trait, covariates, scaling, cutoff and analysis settings if they differed from the height example. If the family file is elsewhere, supply `--pedigree` to the Python command as well. The output contains new sibling summaries and QC. The script checks samples, pedigree, map, support, LD weights and masks. New runs record checksums of the external calibration and crossover maps. The script stops if the calibration changes unexpectedly. If an older run lacks checksums, verify the inputs from your records. Keep the original VCFs unchanged. A matching sample order alone cannot establish that every genotype is the same. A new design and any derived GRM must use the new sibling calls together. No further segment inference is needed for this comparison. If only the final design survives, return to the phased genotypes for sibling inference.

For a matched comparison of frequency and LD panels, repeat the Python command on a completed automatic run with `--replace-reference 'calibration/alt_chr@.ibd.reference.tsv.gz'` and a fresh `--out` directory. Keep the caller and crossover maps fixed. This option overrides `IBD_REFERENCE` and checks every retained marker against the original list. The new QC file records both calibration sources. Rebuild the design and fit as above. If the MAF filter changes the markers, build both references on the intersection and recompute LD there before starting a new baseline run. [Comparing reference panels](../../docs/ibd_hbd.rst#comparing-references-on-the-same-snps)

The reference supplies allele frequencies and LD weights for sibling IBD. It is separate from the use of PCs to adjust the mean and variance of each phenotype and from the choice of MAF and LD bins for WGS. The pooled GRDR analysis does not require imputed parental genotypes. For a large mixed cohort, use a panel representing the participating populations. If you also plan to impute missing parents, evaluate masked-parent dosage error separately. See the [chromosome 22 reference comparisons](../../docs/ibd_hbd.rst#which-errors-matter-when-the-reference-comes-from-another-population).

### Starting from phased BGEN in another cohort

The All of Us release loader discovers VCFs. To start from local phased BGEN, use the same chromosome script with a tab-separated manifest. Keep the column names below. The second column accepts a `.bgen` file or an indexed phased VCF.

```text
chrom	vcf	map	scaffold
chr1	panel/chr1.bgen	maps/chr1.map	markers/chr1.tsv
```

For the bundled GRCh38 map set the third field to `default` or omit the map column from the header and rows. For a custom map in this manifest, provide a four-column PLINK file because `call_chromosome.sh` passes it to external hap-IBD. SNIPar’s own `--map` option also accepts headered `pposition gposition` files. Use a two-column chromosome and bp scaffold on the same build. For an already filtered SNP panel, `all` in the scaffold column selects every valid site within map support. Use a matching `.sample` file if the BGEN lacks sample IDs. Check the first listed allele is the intended REF and supply diploid phased calls. Both haplotype probabilities must exceed 0.99. The workflow removes scaffold sites with missing calls. Inspect the retained counts and gaps.

```bash
bash examples/rdr_aou/call_chromosome.sh manifest.tsv chr1 genotyped.tsv families.tsv shards
```

The script streams the selected BGEN samples and markers to VCF before the existing sibling and haplotype workflows. It does not convert the whole input cohort. Run this once per chromosome and join the shards as above. For marker analyses, `snipar-rdr snp-grm --bgen` and `snp-rhe --bgen` read the original genotypes. If using origin labels from the corrected VCF, supply the corrected files with `--phase-vcf` and the labels with `--origins`. Raw BGEN copy indices can change during family phasing.

### Reuse a common-SNP panel for multiple GRDR fits

With the phased BGEN pattern in `$BGEN`, build the matrices once and keep the entire directory in the Workbench. The builder assigns parental origin automatically using the bundled GRCh38 map. Supply the matching `--map` at this step if needed.

```bash
snipar-rdr snp-grm --bgen "$BGEN" --pedigree pedigree.tsv \
  --min_maf 0.01 --out common_matrices
snipar-rdr snp-rhe --matrices common_matrices \
  --phenotypes height.tsv --pheno height_std --between-only --out height_grdr
```

Use a new output directory for each phenotype. The saved matrices retain the full genotyped sibling references when the measured sample changes. Read `snp_sum` in `height_grdr/fitted_components.tsv` and compare its `fitted_se` with `numerical_se` in `height_grdr/estimates.tsv`. See the [randomized GRDR guide](../../docs/rdr_randomized.rst) for reuse conditions.

## 4. Check the measurements and uncertainty

Standalone duoHMM models transmission along the two typed parental homologs and the phase of the child. The transmitted parental homolog may change at a crossover. A change of which stored child copy is maternal within a chromosome is a phase switch. The program uses the pedigree to correct phase, with paternal-first and maternal-second child copies when an edge is observed. The origin file records the **child copy** inherited from the typed parent. Signed IBD uses the sharing of that copy relative to the typed parent’s two copies. The analysis does not require a chromosome-wide label for a grandparent or an inferred genome for an absent parent. [duoHMM methods and software](https://mathgen.stats.ox.ac.uk/genetics_software/duohmm/duohmm.html) · [hap-IBD input and haplotype convention](https://github.com/browning-lab/hap-ibd)

Inspect `shards/chr*/chr*.family_phase.json` for the number of typed edges, genotype checks, parent–child opposite homozygotes and trio Mendelian inconsistencies. A change in heterozygote order also includes whole-chromosome orientation and is **not** a switch-error count. The origin caller uses homozygous-parent/heterozygous-child anchors, smooths their evidence along the genetic map and omits unsupported bins and bins contradicting the pedigree-phased orientation. Its probability threshold is a working threshold. The full-trio `joined/trio_origin_check.tsv` now measures agreement after both parents were available to the phaser. For an independent test of the downstream family correction, physically remove one parent **before** duoHMM and reveal that parent only at evaluation sites. Report both coverage and concordance and stratify by ancestry, marker density and tract length. The original population-phasing inputs to a real v9 release may have used relatives, so this masks the additional pedigree step. Check both parental roles.

### How the workflow measures sibling relatedness

IBD0, IBD1 and IBD2 count the parents who transmitted the **same physical homolog** to both siblings. Mendelian imputation uses this information. GRDR uses all matches **by descent**. If the siblings receive different homologs from each parent, but one paternal copy in one sibling matches the other sibling’s maternal copy by descent, their transmission state is IBD0 and their relationship is ½. Neither sibling need be autozygous.

`sibling-hbd` integrates the posterior relationship R and both autozygosities F over the common mask. The GRM uses R off the diagonal and 1 + F on the diagonal. The squared-difference analysis uses R − (F₁ + F₂)/2. The automatic screen assigns zero F and uses the expected transmission count divided by two on unflagged chromosomes. Use `SIBLING_HBD=1` for known inbred pedigrees. Between families hap-IBD supplies the copy matches. [Worked example](../../docs/ibd_hbd.rst#which-sharing-measure-should-i-use)

In five sequenced 1000 Genomes families on chromosome 22, mean absolute error in relatedness on intervals validated by parental transmissions was 0.0229 for native phased snipar and 0.0940 for 2 cM hap-IBD with neither parent available. With one parent available it was 0.0081 and 0.0357. With a larger phasing panel and 1 cM hap-IBD, the methods nearly tied on individual IBD states (92.28% and 91.89%), while relatedness error still favored snipar (0.0214 and 0.0546). These are parent-masked, single-chromosome measurements in five families. These historical results predate the current LD sampling rule. Repeating the phased comparison on the same five families and 34,350 SNPs with both parents masked, mean absolute error for the hard calls was 0.0253 with ten siblings supplying frequencies and LD and 0.0034 with an external panel of 728 people. Use `IBD_REFERENCE` to apply this calibration. [Calibration and limitations](../../docs/ibd_hbd.rst#validation-and-limits) · [Chromosome 22 results and pipeline replay](sibling_chr22_validation.json) · [Quad validation method](https://doi.org/10.1038/s41588-022-01085-0) · [1000 Genomes release](https://doi.org/10.1016/j.cell.2022.08.004)

Use a fresh output directory when switching an existing analysis. Inspect `joined/sibling_qc.json` or the individual `shards/chr*/chr*.sibling_ibd.json` files for the number of pairs, retained SNPs and callable cM on each chromosome. With the default caller, in SQLite `metadata`, `sibling_native_pair_cm` and `sibling_hbd_pair_cm` report how much genetic length came from each source, summed over pairs. Check the common mask before fitting. A genotype-only run (`RUN_THROUGH=segments`) writes all inputs for the design command below. `run_workbench.sh` runs it automatically for the standard height analysis.

```bash
snipar-rdr design --pedigree "$out/families.tsv" --genotyped "$out/genotyped.tsv" \
  --segments "$out/joined/segments.tsv.gz" --origins "$out/joined/origins.tsv" \
  --mask "$out/joined/mask.tsv" --hbd "$out/joined/hbd.tsv.gz" \
  --sibling-states "$out/joined/sibling_states.tsv.gz" --out "$out/design.sqlite"
```

### Siblings with one genotyped parent

For a full sibship with one genotyped parent, the corrected phase links one local copy of each child to that parent. On the typed side, subtract the mean of the parent’s two haplotypes from the child’s transmitted haplotype. On the untyped side, subtract the mean of those other child copies across **all genotyped full siblings**, including the focal child and any sibling without a phenotype. For two siblings the first child’s untyped-side term is half the difference of their untyped-side transmissions, and the second child’s term has the opposite sign.

The design adds the two deviations before calculating signed IBD across families. This includes typed–typed, typed–untyped, untyped–typed and untyped–untyped comparisons wherever both homes support them. The pooled fit estimates one common direct additive variance. The same family also contributes its measured sibling pairs to the within-family components.

Origin support is intersected across the genotyped siblings on the common genetic map. Under the default `--origin-policy partial`, unsupported intervals contribute the child's diploid deviation from the sibship mean. A singleton then contributes zero on that interval. With `fallback`, incomplete joint coverage uses diploid sibling centering across the whole map. With `strict`, incomplete joint coverage stops the design build. For a newly built cache, inspect the child-weighted coverage with

```bash
sqlite3 "$out/design.sqlite" "select json_extract(json,'$.one_parent_sibship_split') from metadata"
```

The 22-chromosome synthetic Workbench fixture contained 16 such families and 32 children. The split covered **98.46% of their child-weighted callable map** under the default policy. The 96 informative cross-family rows and all 60 sibling rows reproduced the design from that phase-refinement experiment.

The masked-phase command below compares order and switch errors with and without pedigree correction on identical informative loci. Its small disjoint-trio sample isolates the named edge at the refinement stage. The computed phase and IBD files are tied to the same VCF and copy ordering. For a full A/B pilot, rerun in fresh output directories with `FAMILY_PHASE=release` and the default `FAMILY_PHASE=duohmm`, keeping the starting SNP set, people and map fixed. Compare signed transmissions and their first-stage information, IBD lengths and fragmentation by relationship, as well as final estimates. The release-phase setting skips standalone duoHMM for hap-IBD and for the origin labels. The dedicated snipar sibling analysis still uses its observed pedigree.

```bash
python examples/rdr_aou/check_masked_phase.py --run "$out" --max-trios 32 \
  --scratch "$out/phase-audit-scratch" --bcftools "${BCFTOOLS:-bcftools}" \
  --duohmm "${DUOHMM:-duohmm}" --out "$out/masked-phase.json"
```

The checker evaluates up to 32 disjoint trios by default. Set `--synthetic-fixture` when auditing the example, and use a new output JSON path for each run. Set `--chromosomes chr1 chr2` for a short pilot. This validation reads one chromosome into memory. Use a bounded pilot roster for a biobank audit and keep validation files inside the workspace.

To check whether a one-parent or sibling comparison retains a parental-relatedness component, mask parents in observed trios and compare the measured instrument with the known complete family.

```bash
for mode in sib duo trio; do
  snipar-rdr mask-parents --pedigree "$out/families.tsv" --genotyped "$out/genotyped.tsv" \
    --segments "$out/joined/segments.tsv.gz" --mask "$out/joined/mask.tsv" \
    --origins "$out/joined/origins.tsv" --min-children 2 --focal-only \
    --mode "$mode" --out "$out/calibration-$mode"
done
```

### Compare covariance weights on the same height sample

To examine fitted **IBD** weights separately, build one matched diploid matrix and use the complete scores. This is an optional comparison. It can use substantially more memory and showed poorer coverage under some forms of geographic confounding. Preserve the phenotype, covariates and first stage of the primary run.

```bash
bash examples/rdr_aou/marker_grm.sh "$out" "$out"
cov=(age male)
for ((i=1; i<=${N_PCS:-10}; i++)); do cov+=("pc$i"); done
snipar-rdr joint12 --design "$out/design.sqlite" --grm "$out/diploid.npz" --materialize-scores \
  --phenotypes "$out/inputs/phenotypes.tsv" --trait y --covariates "${cov[@]}" \
  --duo-trio-denominator "${DUO_TRIO_DENOMINATOR:-qr}" \
  --jackknife-groups 0 --ibd-working-weights \
  --out "$out/height_joint12_fitted_weights"
```

Compare the `joint12` row in the two estimates files. The new fit uses genome-wide IBD and sibship covariance to weight every available segregation component. Inspect the estimated working covariance, individual weights and numerical diagnostics in the fitted run’s QC JSON. The 95-offspring synthetic Workbench height fixture has only 32 complete trios. Its trio likelihood reaches a covariance boundary, so this optional command reports a convergence failure for that fixture. The matched 9,518-offspring benchmark tests the fit with 1,768 complete trios. [Fitted-weight equations and output fields](../../docs/rdr_working_covariance.rst)

For mixed ancestry, report the component counts, ancestry adjustment, largest pedigrees and retained map alongside the pooled estimate. A pooled slope can change with heterogeneity of direct effects, ascertainment or tract detection. The fitted IBD weighting experiment above is distinct from using fitted genomic SEs for WGS components.

Keep participant-level artifacts inside the authorized environment. Staging VCF subsets, sorting haplotype tracts and factoring the sibling-contrast matrix can require substantial local disk and RAM. Measure resource use on a representative subset first. For the exact twelfth component, storage grows quadratically in the number of measured contrasts and factorization time generally grows cubically. Production All of Us accuracy, cohort yields and resource consumption have yet to be measured. [Estimator and output reference](../../docs/rdr.rst)

### Rerun saved calls at different between-family cutoffs

Start with the **original 2 cM** joined output. Run this once per cutoff, in Bash, with new output paths and exactly the phenotype and covariates from the run being compared.

```bash
pcs=()
for i in {1..10}; do pcs+=("pc$i"); done
for cm in 4 3 2; do
  bash examples/rdr_aou/rerun_cutoff.sh "$run" "$cm" "$run/matched_$cm" \
    "$run/inputs/phenotypes.tsv" y age male "${pcs[@]}"
done
```

Each run uses the entire 2 cM HBD file, fixed origins, map mask, phased snipar sibling states and all original sharing within any nuclear family, including co-parents. The threshold uses mapped end minus start cM before masking. Each run stores a new design. Set `BUILD_MARKER_GRM=1` only if a separate diploid matrix is also wanted. Use the same measured roster and phenotype denominator and compare the working SEs of `existing` and `joint12`. Their squared ratio estimates relative information under the working model. The sum of the between-family weights does not measure the fraction of information they supply. Inspect numbers of typed parents, informative families, origin coverage and first stages for each direction. For the phenotype-scale comparison reuse one matched design. Report the ancestry filters, retained family counts by ancestry, PC source and exact covariates used.

The cutoff driver requests zero pedigree deletions. Its primary interval uses the standard sibship working covariance. For a secondary SE on the final pooled fit, build the matched diploid matrix and request `--grm PATH --materialize-scores --ibd-working-se`. Inspect the numerical MCSE. The interval in the main estimates file continues to use the standard working SE. The [WGS workflow](WGS.md) estimates pooled MAF in all genotyped family members and dosage LD in up to 20,000 randomly selected offspring, one per pedigree block. Only the LD split is subsampled. Check the number of unsupported rare sites before proceeding to all chromosomes. The one-chromosome pilot calculates its own LD medians within MAF bands. The genome-wide analysis recalculates those medians across all 22 autosomes.
