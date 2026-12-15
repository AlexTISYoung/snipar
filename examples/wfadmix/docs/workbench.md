# From All of Us CDRv9 to within-family estimates

For ordinary pedigrees or KING and ages/sex use the [native command and batch examples](native.md). The special release-specific workflow below also screens conflicting family components and preserves known parents with unresolved roles.

Start with the [family-batched Workbench driver](workbench_pipeline.md) for unknown ancestries, explicit pedigree phase correction and reuse of the GRDR intake. The alternative below uses Hail, a narrower age window, preselected donor labels and a common complete-case mask suitable for small samples.

The local run below is entirely synthetic. The remaining steps form a Controlled Tier protocol and executable adapters. No All of Us genotypes, pedigrees, phenotypes or workspace files were retrieved or analyzed here. The BigQuery, Hail and cloud file steps require an authorized Researcher Workbench environment and a pilot before use at scale.

## Run the local example

Run from the examples/wfadmix directory after installing the package. The generator can write to a new location if you want to preserve the included fixture.

```bash
python run.py workbench demo --out runs/toy
p=runs/toy/prepared
pgs.py --transmission score --families "$p/families.tsv" --vcf "$p/phased.vcf" \
  --map "$p/map.tsv" --calls runs/toy/truth.tsv --sources A B --out runs/toy/analysis
pgs.py --transmission fit --scores runs/toy/analysis/scores.tsv --axes A --baseline B \
  --out runs/toy/analysis/estimates.json
```

[The fixture](../examples/workbench/) contains 16 families in each configuration, including multiple offspring per family. At 200 markers across two synthetic chromosomes, 20 offspring have two genotyped parents, 20 have one and 48 have siblings only. The seed is 89123. The simulation draws two parental mosaics per parent, independent recombinant gametes per offspring and random haplotype order per chromosome. The source A marker fraction enters a fictional height in cm with slope 10, intercept 165, shared family noise SD 3 and individual noise SD 1. The analysis integrates physical distance between markers, so endpoint weights differ slightly from this generator's uniform marker weights. [Generator](../experiments/workbench_demo.py)

With true local calls and inferred parent of origin, the pooled slope was **9.463 cm per 100% substitution of A for B** (cluster SE 2.819, 95% interval 3.791 to 15.134). There were 2,487 informative genotype anchors among 8,000 child-marker observations with an observed parent. Compare `orientation.tsv` to `truth_origins.tsv` by chromosome, position, child and parent1. The latter file is withheld from the inference. The independent reference VCF has 30 donors per source. To measure additional inference error, repeat the score command with [FLARE calls from this same fixture](../results/lai/workbench_calls.tsv.gz) and a fresh output directory. See [local ancestry benchmarks](local_ancestry.md).

## Pin the release and inputs

Use **Controlled Tier C2025Q4R6**, data cutoff 1 January 2025, released 26 June 2026. The [data dictionary](https://support.researchallofus.org/hc/en-us/articles/360033200232-Data-Dictionaries) identifies the BigQuery dataset as `wb-silky-artichoke-2408.C2025Q4R6`. The [incremental release](https://support.researchallofus.org/hc/en-us/articles/54025043766548-Incremental-Data-Change-for-Curated-Data-Repository-Version-9-Local-Ancestry-Inference-and-Multi-omics-Data-Updates) adds restricted-coverage local calls. Record exact object URIs, generation IDs, checksums, software versions, command lines, inclusion counts and query job IDs within the workspace. Check current known issues in the [genomics quality report](https://support.researchallofus.org/hc/en-us/articles/50655639562900-All-of-Us-Genomics-Multi-omics-Quality-Report), including Appendix W for local ancestry.

Keep all participant-derived data and logs in the Workbench. Never transfer rows or identifiers into Git, chat, or an external API. For any public result, check direct and inferable counts under the [dissemination policy](https://support.researchallofus.org/hc/en-us/articles/22346276580372-Data-and-Statistics-Dissemination-Policy), including the restriction on counts 1–20. Labels describe genetic similarity to chosen donors. They identify neither personal identity nor Tribal affiliation. Follow the [respectful research policy](https://support.researchallofus.org/hc/en-us/articles/29223622537108-Respectful-Research-Involving-American-Indian-and-Alaska-Native-AI-AN-Populations) where applicable.

| Input inside the workspace | Purpose |
|---|---|
| srWGS relatedness TSV and **all-sample** genomic QC TSV | Candidate related pairs, `s`, `fail_*` fields and 16 `pca_features`. Avoid the unrelated-sample pruning list. |
| CDRv9 statistically phased srWGS VCFs with indexes, autosomes 1–22 | Common genotype source for all relatives, transmitted scores and local ancestry. Use GRCh38 coordinates and the matching indexed FASTA. |
| OMOP person, measurement and concept tables | Earliest qualifying program-measured adult height. |
| Reviewed GRCh38 common SNPs for relatedness, a phased reference VCF for LAI, donor codes and an independently pinned map | Keep the relatedness screen separate from the ancestry and PC manifests. A concrete map choice is [Beagle's GRCh38 HapMap PLINK file](https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/). |

The [CDRv9 genomic guide, pp. 16–26](https://support.researchallofus.org/hc/en-us/article_attachments/52660257034132) describes the files and schemas. Statistical phase comes from Beagle 5.5 with HapMap interpolation after targeted VDS QC. The phased QUAL is a placeholder (-10). Do not threshold it. Phasing can fill missing genotypes. A complete GT matrix alone cannot establish that every allele was observed before phasing. Use release FT and VDS concordance checks for validation before interpreting transmissions.

## Extract and confirm pedigrees

Run the following from the examples/wfadmix directory **inside** an authorized workspace. Use a fresh secure working directory outside the checkout. Configure `WORKSPACE_CDR` with the [Workbench setup notebooks](https://support.researchallofus.org/hc/en-us/articles/52861503885460-Frequently-Asked-Questions). Set `RELEASE` to the mounted v9 directory, `PROJECT` to the billing project, `W` to a local Workbench directory and `STORE` to a fresh permitted workspace bucket prefix. Stage `kin.tsv`, `qc.tsv` and the indexed `GRCh38.fa` at `$W` using the data dictionary. The cloud steps additionally use google-cloud-bigquery, Hail 0.2 with Spark and storage access, the gcloud CLI and bcftools.

Prepare `$W/shards.tsv` as an ascending, headerless two-column TSV of autosome number and indexed VCF path readable by HTSlib. `$W/related.tsv` holds two columns, e.g. `chr1` and one-based POS, for a genome-wide common SNP set with one variant per position. A suitable starting set is the release's ancestry projection sites after removing ambiguous/multiallelic loci and long-range LD regions. Check candidate counts before launching PC-Relate, whose pair space grows quadratically. Start with a bounded pilot containing entire connected components and a diverse calibration set.

```bash
set -euo pipefail
python -m scripts.workbench_extract cohort --project "$PROJECT" --kin "$W/kin.tsv" \
  --qc "$W/qc.tsv" --issue8 "$RELEASE/known_issues/v9_known_issue_8_wgs.txt" --out "$W/in"
bash scripts/workbench_subset.sh "$W/shards.tsv" "$W/in/candidates.txt" \
  "$W/related.tsv" "$W/GRCh38.fa" "$W/related.vcf.gz"
gcloud storage cp "$W/related.vcf.gz" "$W/in/scores.tsv" "$STORE/"
python -m scripts.workbench_extract relate --vcf "$STORE/related.vcf.gz" \
  --scores "$STORE/scores.tsv" --scratch "$STORE/hail" --dest "$STORE/rel.tsv"
gcloud storage cp "$STORE/rel.tsv" "$W/rel.tsv"
python -m scripts.workbench_extract merge --kin "$W/kin.tsv" --rel "$W/rel.tsv" --out "$W/in"
pgs.py --transmission workbench pedigree --input "$W/in" --out "$W/screen"
```

[The extractor](../scripts/workbench_extract.py) screens release kinship ≥0.177 and excludes candidates missing from the all-sample QC table or triggering any residual test. Verify file schemas before running, especially JSON arrays and boolean fields. The phenotype query joins on research ID and uses the [program height concepts](https://support.researchallofus.org/hc/en-us/articles/29888188023060-Introduction-to-All-of-Us-Physical-Measurement-Data-Collection-and-Transformation-Methods) 3036277 and source 903133 with UCUM cm. The example keeps the earliest measurement between 100 and 250 cm at approximate age 21–75. Age uses calendar years because [birth dates are generalized](https://support.researchallofus.org/hc/en-us/articles/4552681983764-Participant-Privacy-Protections). Check unit, age and height distributions before fitting. Keep genotyped parents even without a phenotype. Audit dropped offspring and differing inclusion across families.

Release kinship appears for pairs above 0.1 and **cannot distinguish siblings from parents and offspring**. [Hail PC-Relate](https://hail.is/docs/0.2/methods/relatedness.html#hail.methods.pc_relate) estimates IBD0 on the candidate set using release PCs. The example uses autosomal biallelic SNPs with call rate ≥99%, sample MAF ≥5%, LD pruning at r² 0.1 across 500 kb, ≥10,000 retained loci and individual-specific MAF floor 1%. The merged pair file preserves both kinships. Missing IBD0 or disagreement across the first-degree threshold excludes the connected component. These are starting screens. Calibrate against known transmissions, duplicates, IBD segment patterns and withheld markers, and vary thresholds by ancestry and data quality.

[Pedigree selection](../../../snipar/wfadmix/workbench.py) keeps disjoint nuclear families under the following explicit analysis choices.

- Compare both kinship estimates. Require 0.177 ≤ kinship <0.354 for family edges. Keep weaker links above 0.1 in the graph to quarantine connected larger pedigrees.
- IBD0 from −0.05 to 0.04 suggests a parent–child pair. Orient only for birth-year gaps of 15–60 years. IBD0 from 0.12 to 0.38 suggests full siblings. Quarantine unresolved pairs, duplicate/MZ candidates, overlapping generations, extra relatives and inconsistent graphs.
- Require all observed parent-to-child edges and every pairwise sibling edge. Keep phenotyped children with one or two parents or at least two phenotyped siblings. Each child enters one family. The `samples.tsv` field `role` defaults to `unknown`. Only use `mother` or `father` if independently supported. `parent1` denotes the first sorted observed ID, regardless of role.
- Audit `selection.json`, `pedigree.json`, source and recomputed kinships, and the excluded fraction. Relatedness cutoffs, incomplete sampling and conditioning on simple pedigrees can change the target sample. These are candidate families until validated.

## Harmonize, phase and infer ancestry

Set `PANEL` to a curated GRCh38 reference VCF of phased autosomal biallelic SNPs, numbered 1–22 without a chr prefix, one position per SNP. Use a reviewed independent panel and harmonized forward-strand alleles. Verify panel allele counts and remove rare or poorly supported donor markers before fixing the grid. Freeze a tab-separated donor ID and source label list, no header, as `$W/donors.tsv`. The example below assumes EAS, AMR, EUR, AFR and SAS. Set `HAPMAP` to a directory with the extracted four-column GRCh38 PLINK maps. Prepare a prespecified dense marker panel with adequate map coverage, excluding low-complexity regions and other unreliably mapped sites. The script below assumes this filtering has already been applied to `PANEL`.

```bash
printf 'chrom\tpos\tref\talt\n' > "$W/in/markers.tsv"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$PANEL" >> "$W/in/markers.tsv"
awk 'NR>1 {print "chr"$1"\t"$2}' "$W/in/markers.tsv" > "$W/ancestry.tsv"
printf 'chrom\tpos\tcm\n' > "$W/in/map.tsv"
awk '{sub(/^chr/,"",$1)} $1 ~ /^([1-9]|1[0-9]|2[0-2])$/ {print $1"\t"$4"\t"$3}' \
  "$HAPMAP"/*.map | sort -k1,1n -k2,2n >> "$W/in/map.tsv"
bash scripts/workbench_subset.sh "$W/shards.tsv" "$W/screen/ids.txt" \
  "$W/ancestry.tsv" "$W/GRCh38.fa" "$W/ancestry.vcf.gz"
p="$W/prepared"
pgs.py --transmission workbench prepare --input "$W/in" --vcf "$W/ancestry.vcf.gz" \
  --out "$p" --allow-dot
```

[The subset script](../scripts/workbench_subset.sh) checks REF against FASTA and keeps SNPs with FILTER PASS or dot. Use `--allow-dot` only after verifying that dot means an upstream screened release product. The default requires PASS. WFAdmix marks surviving sites PASS for **its own screen**, including a count of admitted dots. It drops allele mismatches, failed FT when present, missing or unphased GTs and out-of-map sites, rejects duplicate positions and explicit phase-set blocks, and linearly interpolates cM without extrapolation. It counts incompatible transmissions before removing affected sites and fails if a child's rate exceeds 0.5% by default. Inspect `qc.json`, `mendel.tsv`, any `failed_*` diagnostics, and per-chromosome coverage. Resolve build, allele and sample errors at source. A common complete-case mask can shrink sharply with sample size. Check retained genomic span, large gaps, ancestry-dependent losses and sensitivity to restricting to high-quality families.

For PC scores, repeat preparation against the actual loading manifest and compare only scores on matched sites. For parent-of-origin validation, compare the genotype-anchor model here against the pedigree-corrected [duoHMM](https://mathgen.stats.ox.ac.uk/genetics_software/duohmm/duohmm.html) haplotypes, holding out known parents. Use the same marker order and cM map. Run LAI on each corrected phase or apply every documented segment swap to calls and probabilities. The local model does not run duoHMM or reconstruct the private notebook.

### Preferred analysis with coverage of all family members

Use [FLARE](local_ancestry.md) with probabilities on the exact prepared genotypes. The zero internal MAC and MAF limits below assume a prefiltered reference. Restrict the indexed reference panel to retained positions before running. Set `FLARE` to the pinned jar. Rebuild the map on retained positions. Confirm identical sample order, marker keys and genotypes after inference. A mismatch stops conversion. If FLARE filtered markers, reconcile the retained manifest and rerun before scoring.

```bash
awk 'NR>1 {print $1, $1":"$2, $3, $2}' "$p/map.tsv" > "$W/analysis.map"
awk 'NR>1 {print $1"\t"$2"\t"$2}' "$p/map.tsv" > "$W/retained.tsv"
bcftools view -R "$W/retained.tsv" -Oz -o "$W/reference.vcf.gz" "$PANEL"
java -Xmx16g -jar "$FLARE" gt="$p/phased.vcf" ref="$W/reference.vcf.gz" ref-panel="$W/donors.tsv" \
  map="$W/analysis.map" min-mac=0 min-maf=0 probs=true seed=2418 out="$W/fit"
pgs.py --transmission lai convert --input "$W/fit.anc.vcf.gz" --phased "$p/phased.vcf" \
  --out "$W/calls.tsv.gz"
pgs.py --transmission score --families "$p/families.tsv" --vcf "$p/phased.vcf" \
  --map "$p/map.tsv" --calls "$W/calls.tsv.gz" --sources EAS AMR EUR AFR SAS \
  --min-confidence 0.8 --min-coverage 0.95 --out "$W/analysis"
pgs.py --transmission fit --scores "$W/analysis/scores.tsv" --axes EAS AMR AFR SAS \
  --baseline EUR --covariates age --out "$W/analysis/estimates.json"
```

A 16 GB heap is an example pilot setting. Benchmark memory and storage on a small autosome before the full analysis. The scorer holds a chromosome in memory and writes marker-by-child orientation rows. At 1 million retained sites and 1,000 participants the LAI interchange table alone contains a billion rows. Check disk and use family subsets for validation. Review posterior calibration, anchors, switches, parental LAI conflicts, retained span, excluded families, variation per contrast and rank. Repeat with and without confidence filters, alternative donor sets and cM weights. Age adjustment is illustrative. Prespecify other covariates and address participation and relatedness before scientific use. The coefficient and SE use cm per 1.0 (100%) substitution of that donor component for EUR, holding the other represented components fixed, among informative families.

### Sensitivity analysis with the incremental CDRv9 calls

The [release documentation, pp. 16–18](https://support.researchallofus.org/hc/en-us/article_attachments/52660257034132) reports FLARE 0.6.0 calls for **329,756 of 535,662** srWGS samples, restricted to people whose maximum pruned-panel admixture proportion is below 95%. A five-source panel omits a MID-like source. Omitted-source segments can be assigned elsewhere. Conditioning on eligibility of every relative can select on the offspring transmission itself. Compare the primary estimate in all families, the primary estimate restricted to complete eligible families, then the release calls in exactly those families.

Stage the release `sample_ids.txt` and a `lai_shards.tsv` file for the indexed LAI VCFs in `$W`. The `--available` filter restricts **whole analysis families** after pedigree selection. A trio missing an LAI parent stays excluded. Verify `ancestry_groups.tsv` and the VCF codebook (0 EAS, 1 AMR, 2 EUR, 3 AFR, 4 SAS). `AN1` and `AN2` describe the ordered GT copies in those VCFs. These are hard calls with unavailable site confidence. Use their own VCF for scoring, or check against an exactly matched phase and site grid with `--phased`.

```bash
pgs.py --transmission workbench pedigree --input "$W/in" --available "$W/sample_ids.txt" \
  --out "$W/release/screen"
bash scripts/workbench_subset.sh "$W/lai_shards.tsv" "$W/release/screen/ids.txt" \
  "$W/ancestry.tsv" "$W/GRCh38.fa" "$W/release/subset.vcf.gz"
pgs.py --transmission workbench prepare --input "$W/in" --available "$W/sample_ids.txt" \
  --vcf "$W/release/subset.vcf.gz" --out "$W/release/prepared" --allow-dot --source-lai
pgs.py --transmission lai convert --input "$W/release/prepared/phased.vcf" \
  --labels EAS,AMR,EUR,AFR,SAS --allow-hard --out "$W/release/calls.tsv.gz"
```

Repeat score and fit with `p="$W/release/prepared"`, calls in `$W/release/calls.tsv.gz`, outputs under `$W/release/analysis` and `--min-confidence 0`. For the matched rerun, use the filtered `families.tsv` with the original VCF, map and inferred calls on the same sites. Check the intersection of retained markers and chromosome spans before attributing differences to inference. Keep the parent-origin posterior filter separate. Chromosome-wide means cannot substitute for missing site-level calls or reconstruct the absent parent.
