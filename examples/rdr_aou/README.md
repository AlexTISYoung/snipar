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

Install standalone duoHMM, bcftools, PLINK 2, KING and Java and place the hap-IBD jar and the GRCh38 PLINK-format genetic map archive inside the workspace. The default refines the released haplotypes with the verified pedigree before calling any segments. Build the standalone binary from the authors’ source on the Workbench VM, or point `DUOHMM` at an installed binary. The source revision below was used in the synthetic test. It requires a C++ compiler, Boost iostreams and program_options, zlib and make.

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

The 22-autosome fixture includes known parental transmissions and artificial changes of phase within chromosomes. The refined workflow recovered the typed-parent configuration for 96 target offspring and fitted the primary analysis to 95 measured children, including 47 measured sibling dyads and all 12 group deletions. Observed dosages are checked for every genotype at the export boundary. Synthetic clinical rows replace the live BigQuery query. With 144 genotyped people and 132,000 SNPs, all 19,008,000 diploid dosages were preserved. The released-phase and family-corrected runs returned 15,459 and 13,969 IBD segment records respectively. Mean absolute errors in realized relatedness fell from 0.000475 to 0.000421 for siblings and from 0.000491 to 0.000455 for cousins. In 16 separate physically masked trios across all autosomes, chromosome-wide copy assignments using a retained-parent anchor were correct on 87.1–87.2% of informative loci before correction and above 99.99% afterward. The local interval caller was already accurate at the sites it supported. Both workflows correctly assigned all 506,737 sites they called in common. The refined workflow called six additional sites incorrectly. These figures describe the programmed switch pattern on the synthetic marker panel. [End-to-end validation](family_phase_validation.json) · [Physically masked validation](masked_phase_validation.json)

To test the bounded pilot on the same fixture, run the wrapper again with `PILOT_MAX_PEOPLE=72 PILOT_SEED=20261203 JACKKNIFE_GROUPS=4` and a fresh output directory. The same checker verifies that every selected dependency component is intact.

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
3. Extract the fully called, phased, biallelic SNP scaffold. On each chromosome, run standalone duoHMM on the actual typed parent–child edges, starting from the v9 haplotypes. Run hap-IBD once on the resulting family-corrected VCF across all selected people, including HBD. Use the **same corrected VCF** to verify and label child-copy origin on supported intervals. The minimum IBD segment is 2 cM with 100 markers by default. Supply a common `CALLABLE_MASK` where appropriate, then join the chromosomes. A sibling-only family contributes diploid sibling IBD and unlabelled sibling contrasts. A putative missing parent never enters the pedigree phaser as an observed sample.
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

Standalone duoHMM models transmission along the two typed parental homologs and the phase of the child. The transmitted parental homolog may change at a crossover. A change of which stored child copy is maternal within a chromosome is a phase switch. The program uses the pedigree to correct phase, with paternal-first and maternal-second child copies when an edge is observed. The origin file records the **child copy** inherited from the typed parent. Signed IBD uses the sharing of that copy relative to the typed parent’s two copies. The analysis does not require a chromosome-wide label for a grandparent or an inferred genome for an absent parent. [duoHMM methods and software](https://mathgen.stats.ox.ac.uk/genetics_software/duohmm/duohmm.html) · [hap-IBD input and haplotype convention](https://github.com/browning-lab/hap-ibd)

Inspect `shards/chr*/chr*.family_phase.json` for the number of typed edges, genotype checks, parent–child opposite homozygotes and trio Mendelian inconsistencies. A change in heterozygote order also includes whole-chromosome orientation and is **not** a switch-error count. The origin caller uses homozygous-parent/heterozygous-child anchors, smooths their evidence along the genetic map and omits unsupported bins and bins contradicting the pedigree-phased orientation. Its probability threshold is a working threshold. The full-trio `joined/trio_origin_check.tsv` now measures agreement after both parents were available to the phaser. For an independent test of the downstream family correction, physically remove one parent **before** duoHMM and reveal that parent only at evaluation sites. Report both coverage and concordance and stratify by ancestry, marker density and tract length. The original population-phasing inputs to a real v9 release may have used relatives, so this masks the additional pedigree step. Check both parental roles.

### Siblings with one genotyped parent

For a full sibship with one genotyped parent, the corrected phase links one local copy of each child to that parent. On the typed side, subtract the mean of the parent’s two haplotypes from the child’s transmitted haplotype. On the untyped side, subtract the mean of those other child copies across **all genotyped full siblings**, including the focal child and any sibling without a phenotype. For two siblings the first child’s untyped-side term is half the difference of their untyped-side transmissions, and the second child’s term has the opposite sign.

The design adds the two deviations before calculating signed IBD across families. This includes typed–typed, typed–untyped, untyped–typed and untyped–untyped comparisons wherever both homes support them. The twelve-component fit estimates one common direct additive variance. The same family also contributes its measured sibling pairs to the within-family components.

Origin support is intersected across the genotyped siblings on the common genetic map. Under the default `--origin-policy partial`, unsupported intervals contribute the child's diploid deviation from the sibship mean. A singleton then contributes zero on that interval. With `fallback`, incomplete joint coverage uses diploid sibling centering across the whole map. With `strict`, incomplete joint coverage stops the design build. For a newly built cache, inspect the child-weighted coverage with

```bash
sqlite3 "$out/design.sqlite" "select json_extract(json,'$.one_parent_sibship_split') from metadata"
```

The 22-chromosome synthetic Workbench fixture contained 16 such families and 32 children. The split covered **98.46% of their child-weighted callable map** under the default policy. The 96 informative cross-family rows and all 60 sibling rows exactly reproduced the earlier design.

The masked-phase command below compares order and switch errors with and without pedigree correction on identical informative loci. Its small disjoint-trio sample isolates the named edge at the refinement stage. The computed phase and IBD files are tied to the same VCF and copy ordering. For a full A/B pilot, rerun in fresh output directories with `FAMILY_PHASE=release` and the default `FAMILY_PHASE=duohmm`, keeping the starting SNP set, people and map fixed. Compare signed transmissions and their first-stage information, IBD lengths and fragmentation by relationship, as well as final estimates. The historical release-only path calls IBD on the released phase and labels origin afterward.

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

The whole-block jackknife estimates sampling uncertainty conditional on the observed genotype design and the chosen dependence grouping. Check whether a few pedigrees dominate the estimate and whether the grouping captures relevant relatedness. The component covariance, especially its one-home Gaussian working model, can be sensitive to phenotype architecture. For mixed ancestry, report within-ancestry fits with support, component counts and group sizes alongside the pooled estimate. A pooled slope can change with ancestry-specific additive variance, ascertainment or tract-detection quality.

Keep participant-level artifacts inside the authorized environment. Staging VCF subsets, sorting haplotype tracts and factoring the sibling-contrast matrix can require substantial local disk and RAM. Measure resource use on a representative subset first. For the exact twelfth component, storage grows quadratically in the number of measured contrasts and factorization time generally grows cubically. Production All of Us accuracy, cohort yields and resource consumption have yet to be measured. [Estimator and output reference](../../docs/rdr.rst)
