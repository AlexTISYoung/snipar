# Estimate direct additive heritability in All of Us v9

This workflow starts with phased short-read whole genomes and ends with the 12-component observed-segregation estimate for adult height. The family design can also be reused for another quantitative trait. The commands below assume Bash and a current checkout of the snipar development branch.

## 1. Install the tools

From a Controlled Tier Workbench VM, clone snipar in your workspace and run the commands from the **repository root**.

```bash
git clone --branch development/audit-performance https://github.com/AlexTISYoung/snipar.git
cd snipar
python -m pip install . google-cloud-bigquery
snipar-rdr joint12 --help
```

Install bcftools, PLINK 2, KING and Java and place the hap-IBD jar and the GRCh38 PLINK-format genetic map archive inside the workspace. You can set `BCFTOOLS`, `PLINK2`, `KING`, `JAVA`, `PYTHON` and `SNIPAR_RDR` to absolute executable paths. [hap-IBD](https://github.com/browning-lab/hap-ibd) · [Genetic maps](https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/) · [PLINK 2](https://www.cog-genomics.org/plink/2.0/) · [KING](https://www.kingrelatedness.com/)

## 2. Run the synthetic example

The fixture generates phased VCFs, a minimal release layout and clinical rows. It exercises the same SNP extraction, KING inference, origin calling, IBD calling and final fit as the real-data commands. Choose new local output directories.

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

An end-to-end run on all 22 chromosomes recovered the typed-parent configuration for all 96 target offspring. The primary fit included 95 measured offspring and 47 measured sibling dyads. The fixture produced 15,459 IBD records and checked 1,026,164 held-out marker assignments for parental origin. Coverage was 98.7% and concordance among assigned markers was 100%. It completed all 12 jackknife deletions. The estimates themselves fluctuate widely in this small fixture. Synthetic clinical rows replace the live BigQuery query. To test the bounded pilot on the same fixture, run the wrapper again with `PILOT_MAX_PEOPLE=72 PILOT_SEED=20261203 JACKKNIFE_GROUPS=4` and a fresh output directory. The same checker verifies that every selected dependency component is intact.

## 3. Run height in the workspace

Mount the authorized v9 genomic release read-only. Set `RELEASE` to the mounted directory containing `wgs/`, `microarray/` and `known_issues/`. The bucket root is `gs://vwb-aou-datasets-controlled/v9/`. Set `GOOGLE_PROJECT` or `GOOGLE_CLOUD_PROJECT` to your billing project. The distributed SQL uses Controlled Tier v9 `wb-silky-artichoke-2408.C2025Q4R6`. [All of Us data dictionaries](https://support.researchallofus.org/hc/en-us/articles/360033200232-Data-Dictionaries) · [v9 phasing release and issue 8](https://support.researchallofus.org/hc/en-us/articles/52422066751252-Incremental-Data-Change-for-Curated-Data-Repository-Version-9-Genomic-Data)

```bash
export RELEASE=/mounted/controlled/v9
export MAP_ZIP=/workspace/resources/plink.GRCh38.map.zip
export HAP_IBD_JAR=/workspace/resources/hap-ibd.jar
export GOOGLE_PROJECT=YOUR_WORKSPACE_BILLING_PROJECT
export THREADS=8 JAVA_HEAP=16g
out=/workspace/results/height-rdr-pilot
PILOT_MAX_PEOPLE=1000 PILOT_SEED=20261203 \
  bash examples/rdr_aou/run_workbench.sh "$RELEASE" "$MAP_ZIP" "$out"
```

The example caps the pilot at 1,000 candidate **people**, counting parents and unphenotyped relatives. After release QC and phased-VCF eligibility, it connects candidates using all PC-Relate edges at kinship ≥0.10, orders complete components by a seeded hash, and takes groups that fit the cap. Isolated candidates and components larger than the cap are omitted. No component is split. Selection precedes phenotype ascertainment, VCF subsetting, KING and IBD. The pilot bounds the number of genotypes in cohort-level computation. It still scans the release kinship and scaffold inputs. Inspect `inputs/audit.json` for the selected and oversized component counts. The pilot is intended for measurement and runtime checks; the cap can alter the family-size mix.

To run the full eligible roster, invoke the same wrapper without pilot variables, in a new output directory.

```bash
unset PILOT_MAX_PEOPLE PILOT_SEED
out=/workspace/results/height-rdr-v9
bash examples/rdr_aou/run_workbench.sh "$RELEASE" "$MAP_ZIP" "$out"
```

The wrapper performs the following steps.

1. Discover indexed phased VCF shards, array scaffold, ancestry and kinship records. Exclude flagged and issue-8 genomes. Use the first qualifying adult program height, age at measurement, recorded sex and ten ancestry PCs. Keep genotyped relatives who lack a measured outcome.
2. Screen PC-Relate at kinship 0.15 and run KING on candidate families to distinguish full siblings and parent–offspring relationships. Orient parentage using age and sex. Build dependence blocks from kinship connections at 0.10. Inspect the family roster, counts by parental configuration and largest blocks.
3. Extract fully called phased biallelic SNPs on the common scaffold. On each autosome run hap-IBD, including HBD, and orient supported offspring tracts using informative observed-parent/offspring markers. The defaults are 2 cM and 100 markers. Supply a common `CALLABLE_MASK` where appropriate. Join all chromosomes.
4. Build `design.sqlite` and `diploid.npz` from the same mask and observed tracts. The former holds segregation and trio components. The latter supplies the covariance of all measured sibling differences, including different homes.
5. Fit the nine-score diagnostic and the primary 12-component estimator. Read **row `joint12` in `height_joint12.estimates.tsv`**, including `h2`, `working_se` and `jackknife_se`. The QC JSON records component availability, weights, jackknife sizes and deleted-group estimates. The `joint` row is the 11-component predecessor. The `existing` row combines the available sibling and complete-trio moments and working likelihood scores.

To inspect genotype inputs before trait fitting, set `RUN_THROUGH=segments` when invoking the wrapper. For an alternative outcome after a complete run, reuse the genotype caches. Supply unique IDs, a numeric outcome and numeric covariates in a tab-separated file. The fit uses all eligible complete cases for the denominator and rebuilds the sibling contrasts for that mask.

```bash
snipar-rdr joint12 --design "$out/design.sqlite" --grm "$out/diploid.npz" \
  --phenotypes /workspace/traits.tsv --trait bmi --covariates age male pc1 pc2 \
  --jackknife-groups 12 --out "$out/bmi_joint12"
```

Read `joint12_no_raw_tt` alongside the primary mixed-family estimate when present. It reweights all of the other scores with the same pilot and returns its own uncertainty. This comparison is especially relevant when most complete-trio families have a single child.

If every participating nuclear family has a single genotyped offspring and only duos and complete trios contribute, read `joint12_strategy` in the QC JSON. The primary `joint12` fit then combines duo–duo, duo–trio and adjusted trio RDR scores. `joint12_raw` shows the unrestricted scores and `joint12_four` also uses the partial RDR slope. Each row has its own working and grouped standard errors. A typed sibling with a missing phenotype still contributes to the genotype design. [Design-specific derivation and bias comparison](../../docs/rdr.rst)

## 4. Check the measurements and uncertainty

Inspect `joined/trio_origin_check.tsv` for both coverage and concordance among called markers. Repeat the check within ancestry, region of the map, marker density and tract-length strata. Verify the distribution of realized sibling IBD and the fraction of the mask with HBD and supported origins. To check whether a one-parent or sibling comparison retains a parental-relatedness component, mask parents in observed trios and compare the measured instrument with the known complete family.

```bash
for mode in sib duo trio; do
  snipar-rdr mask-parents --pedigree "$out/families.tsv" --genotyped "$out/genotyped.tsv" \
    --segments "$out/joined/segments.tsv.gz" --mask "$out/joined/mask.tsv" \
    --origins "$out/joined/origins.tsv" --min-children 2 --focal-only \
    --mode "$mode" --out "$out/calibration-$mode"
done
```

The whole-block jackknife estimates sampling uncertainty conditional on the observed genotype design and the chosen dependence grouping. Check whether a few pedigrees dominate the estimate and whether the grouping captures relevant relatedness. The component covariance, especially its one-home Gaussian working model, can be sensitive to phenotype architecture. For mixed ancestry, report within-ancestry fits with support, component counts and group sizes alongside the pooled estimate. A pooled slope can change with ancestry-specific additive variance, ascertainment or tract-detection quality.

Keep participant-level artifacts inside the authorized environment. Staging VCF subsets, sorting haplotype tracts and factoring the sibling-contrast matrix can require substantial local disk and RAM. Measure resource use on a representative subset first. For the exact twelfth component, storage grows quadratically in the number of measured contrasts and factorization time generally grows cubically. Production All of Us accuracy, cohort yields and resource consumption have yet to be measured. [Estimator and output reference](../../docs/rdr.rst)
