# From statistical phase to within-family estimates on All of Us

The v9 driver also reports the [All of Us ancestry composition of unique first-degree relatives](ancestry_composition.md) in the KING sample and the retained family roster. These private counts describe the sample and play no role in training or estimating effects.

See the [anonymous donor and FLARE calibration workflow](panel.md) for the independent calibration inputs, fixed model and private pilot commands. The dense [chromosome experiment](callers.md) demonstrates why ancestry validation matters before using model-based scores.

The [Bash driver](../scripts/workbench_pipeline.sh) has three entry points. Use `demo` for a local check with known transmissions, `v9` for a mounted Controlled Tier release and `run` for an independent prepared dataset. Only synthetic inputs were tested here. A successful software check does not establish the accuracy of an ancestry model in a cohort.

## 1. Install and check the statistical pipeline

From the root of the SNIPar development checkout containing this example, use the same Python environment for the package and driver. Run the rest of the commands from `examples/wfadmix`. All output paths must be new. The driver sets a private file creation mask, stops on errors and reports the stage that failed.

```bash
python -m pip install .
pgs.py --transmission --help
cd examples/wfadmix
bash scripts/workbench_pipeline.sh demo runs/demo
cat runs/demo/model/diagnostics.json
cat runs/demo/validation.json
cat runs/demo/estimates.json
```

The generator makes 136 people in 48 families, 60 unrelated discovery genomes and 200 SNPs across two chromosomes. The driver withholds donor names, ancestry calls and true transmissions. It swaps the two copies of the first child in each family beyond 50 Mb on each chromosome, then fits a common source model and analyzes three family batches. The synthetic outcome has an effect of +10 cm per 100% substitution of A for B. It has a shared family intercept and independent residual noise.

| Check | Result for the default seeds |
|---|---|
| Number of components | 2 of the candidates 1, 2, 3, 4 |
| Known child markers with a typed parent | 8,000, including 3,200 exchanged input copies |
| [Called and correct](../results/workbench_pipeline/validation.json) | 7,492 called, 7,489 correct, 93.65% coverage and 99.96% correct among calls |
| Genotype dosage preserved | 27,200 of 27,200 sample-marker checks |
| [Pooled analysis](../results/workbench_pipeline/estimates.json) | 87 of 88 children, 47 families. C1 replacing C2 gave +9.308 cm per 100% substitution, SE 2.902, 95% interval 3.467 to 15.150 |

C1 corresponds to A in this seed. Component order can change between independent training runs. Compare fitted allele frequencies to align components before comparing signs. Use the [three-source worked example](learned.md) for a mixed discovery panel, single-source families and a separate truth audit of tract inference. See [simulations](simulation.md) for joint assortment on ancestry and phenotype.

## 2. Test the release interface without participant data

Install bcftools, PLINK 2 and native KING on PATH. This example used bcftools 1.22, PLINK 2.0.0-b.1.4 and KING 2.3.2. Use `BCFTOOLS`, `PLINK2`, `KING`, `PYTHON` and `SNIPAR_PGS` to override executable names. `RDR_AOU` defaults to the sibling `examples/rdr_aou` directory.

```bash
F=runs/grdr
python scripts/workbench_v9_fixture.py --out "$F"
awk 'BEGIN {print "ID1 ID2 PropIBD"} NR>1 {print $1,$2,$4}' \
  "$F/relationships_truth.tsv" > "$F/relatives.seg"
OMOP_ROWS="$F/clinical.tsv" N_PCS=2 TRAIN_PEOPLE=60 K_GRID="1 2" \
  KING_BATCH_SIZE=32 BATCH_PEOPLE=28 GRM="$F/relatives.seg" \
  bash scripts/workbench_pipeline.sh v9 "$F/release" "$F/maps.zip" runs/mock-v9
cat runs/mock-v9/king/relationships.kin_qc.json
cat runs/mock-v9/roster/pedigree.json
cat runs/mock-v9/grm.json
```

[The fixture builder](../scripts/workbench_v9_fixture.py) extends SNIPar's GRDR `v9_fixture.py` with 60 anonymous unrelated donors. It uses local synthetic SQL output. The relationship file above uses simulated realized sharing for the sparse fit. No network or cloud credentials are needed. Keep the paths separate from any real release.

The 23 indexed shards include two chromosome 1 shards in reverse filename order. The analysis retained 13,200 SNPs across 22 autosomes. Of 144 candidate individuals, [KING](../results/workbench_pipeline/mock_king.json) identified 96 parent–offspring and 60 full-sibling pairs across five batches. [The family screen](../results/workbench_pipeline/mock_pedigree.json) excluded 12 complex components and one with insufficient observed outcomes. Three analysis batches yielded 765,600 genotype dosage checks. The [sparse fit](../results/workbench_pipeline/mock_grm.json) used 46 children in 23 families, with 8 children in trios, 8 in duos and 30 in sibling-only families. It retained 44 between-family pairs in 12 dependency blocks.

**This second example tests a failure mode.** The unrelated donor frequencies have two clear components, while the original GRDR family genotypes have no corresponding two-source history. The outcome has no ancestry term. The projected scores have very little within-family variation, with [residual sum of squares](../results/workbench_pipeline/mock_estimates.json) 0.00483. Both fitted random-effect variances hit zero. The resulting coefficient is unstable and has no interpretable ancestry target. Check identification and transfer even when the source count is clear in discovery.

## 3. Prepare a private Workbench pilot

Use an authorized Controlled Tier VM. Keep all genotypes, identifiers, model files, intermediate tables, logs and participant-derived diagnostics inside the authorized environment. Check the [dissemination policy](https://support.researchallofus.org/hc/en-us/articles/22346276580372-Data-and-Statistics-Dissemination-Policy) for direct and inferable cells including counts 1–20 before releasing summaries. See [release details and safeguards](workbench.md) and the [v9 genomic update and issue 8](https://support.researchallofus.org/hc/en-us/articles/52422066751252-Incremental-Data-Change-for-Curated-Data-Repository-Version-9-Genomic-Data).

Mount the v9 genomic release read-only using the approved workspace procedure. Supply the directory containing `wgs/`, `known_issues/` and `microarray/`. Stage the [GRCh38 PLINK map archive](https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip) in the workspace. Confirm the release and build against the [data dictionary](https://support.researchallofus.org/hc/en-us/articles/360033200232-Data-Dictionaries), record object generations and map checksum, and install `google-cloud-bigquery` in the active environment. Pin the checkout, tool versions, seeds, billing project, SQL job and configuration in a private run log.

```bash
set -euo pipefail
umask 077
python -m pip install google-cloud-bigquery
export RELEASE=/mounted/controlled/v9
export MAP_ZIP=/workspace/resources/plink.GRCh38.map.zip
export GOOGLE_PROJECT=YOUR_WORKSPACE_BILLING_PROJECT
export TMPDIR=/workspace/private/scratch
mkdir -p "$TMPDIR"
out=/workspace/private/height-admix-pilot
unset OMOP_ROWS GRM LAI
aux="$RELEASE/wgs/short_read/snpindel/aux"
test -s "$aux/qc/flagged_samples.tsv"
test -s "$aux/relatedness/samples_relatedness.tsv"
test -s "$aux/ancestry/ancestry_preds.tsv"
test -s "$RELEASE/known_issues/v9_known_issue_8_wgs.txt"
test -d "$aux/phasing"
test -d "$RELEASE/microarray/plink"
test -s "$MAP_ZIP"
PILOT_MAX_PEOPLE=1000 PILOT_SEED=20261203 TRAIN_PEOPLE=192 \
  K_GRID="1 2 3 4" BATCH_PEOPLE=64 DECODE_PEOPLE=16 \
  bash scripts/workbench_pipeline.sh v9 "$RELEASE" "$MAP_ZIP" "$out"
```

The pilot limits genotyped candidate **people** before outcomes are examined, including parents with no measured height. Unrelated discovery samples are additional. The cap restricts downstream cohort computation. It still requires genome-wide reads of the release. GRDR's intake can separately subset multi-shard chromosomes before this driver reads the originals for discovery and query together.

## 4. Trace the stages and quality gates

1. **Select candidates and outcomes.** GRDR's `v9_height.py` checks all autosomes by index and reads the CDR `wb-silky-artichoke-2408.C2025Q4R6`. It removes release-flagged genomes and known issue 8 samples, screens kinship at 0.15, intersects first-shard IDs and samples intact dependency components connected at 0.10 for a pilot. The supplied `height_v9.sql` takes the earliest program height from age 18 through 1 January 2025, concepts 3036277 and 903133, unit 8582 and 100–250 cm. Outcome eligibility includes valid age, recorded sex and ten available release PCs by default. The fit adjusts for measurement age and the recorded male indicator. PCs used for availability screening do not enter the default regression. Genotyped parents remain eligible with missing outcomes. Inspect `v9/audit.json` and query results.
2. **Make a common grid.** [The intake adapter](../scripts/workbench_v9.py) takes positions within the map bounds from the released array BIM scaffold. It retains one SNP at least `MIN_BP=50000` bp from the previous selected position, then intersects with phased biallelic WGS SNPs. It rejects duplicate positions, missing samples, ambiguous phase sets, and inconsistent map or allele ordering. The v9 default accepts PASS or dot for release-screened markers. Set `ALLOW_DOT=0` for PASS only. Check the meaning of FILTER and genotype FT against the actual release. Statistical phase may contain imputed calls. Validate against observed genotypes before interpreting transmissions. Distance thinning alone cannot remove long-range LD. For a prespecified validated mask, use the custom input path below.
3. **Verify families.** PLINK 2 retains genotyped candidate markers with MAF ≥0.05 and missingness ≤0.01 for KING. GRDR's `king_batches.py` uses native `--related --degree 1 --noscreen 1`. The nuclear screen requires kinship 0.177–<0.354 and a matching PO or FS classification. Parent direction requires a 15–60 year gap at a common date. Parent 1 is the first observed parent by ID, with biological role unknown. Unresolved, duplicate and multigeneration groups are excluded. Without a GRM, additional weak connections also exclude groups. With a GRM, unclassified weaker links can connect separate nuclear families. Supply a relationship file covering them and compare retained cross-family counts. Check `king/relationships.kin_qc.json` and `roster/pedigree.json`.
4. **Train without labels.** The v9 adapter samples independent discovery candidates by seeded hash after removing flagged, issue 8, family and all listed kinship endpoints. Verify residual relatedness, representation and batch effects. The complete phased training grid is frozen once. `learn fit` uses at least max(30, 5K) people and 50 sites. Inspect `grid/qc.json`, `grid/span.json` and `model/diagnostics.json`. Compare held-out scores, agreement across starts, membership and sensitivity to further thinning. Default `STARTS=3`, `ITERATIONS=25`, `FIT_SEED=625` and `TRAIN_SEED=625` are pilot choices. Expand the K range if a boundary solution merits investigation. One supported component produces `NO_CONTRAST` and stops before family inference.
5. **QC whole families in batches.** Hash order keeps family members together. A missing GT drops a site only in that analysis batch. `MIN_GRID=.90` requires the retained count, bp span and cM span each to cover that fraction of the training grid on every chromosome. Inspect `batches/*/qc/{qc.json,mendel.tsv,span.json}` for errors, gaps and losses. A child's incompatible fraction above `MAX_ERROR=.005` stops the run. Fix sample swaps or map problems before loosening a threshold. Require comparable coverage across families and repeat using a stricter common mask as a sensitivity check.
6. **Correct phase before decoding.** `phase` uses Mendelian anchors and linked-marker posterior probabilities for each typed parent. The driver passes `MIN_ORIGIN=.9` and `SWITCH_RATE=.05` per Morgan. A compatible SNIPar [joint posterior pattern](joint.md) can be supplied in `JOINT`. Inspect `phase/orientation.tsv` and `phase/phase.json` for switches, unresolved positions, anchors and dosage conservation. Sibling-only families use diploid contrasts. See [phase validation](phase.md).
7. **Project all individuals.** `learn project --allow-subset` takes a strictly ordered subset of the original grid, retaining exact bp, REF, ALT and cM. It uses the corrected `phase/phased.vcf` and one global model across all chromosomes and batches. Fit and projection share `GENERATIONS=10`, `SINGLE_PRIOR=.2` and `SHRINK=.25`. Inspect `calls.tsv.gz.json` and `calls.tsv.gz.samples.tsv`. Keep people with support for a single source. Never select families by an offspring admixture cutoff. Current precomputed v9 ancestry calls have restricted coverage and can be out of phase with corrected genotypes.
8. **Score then fit once.** `score --phase-dir` reuses the original orientation uncertainty. Defaults use bp weights, `MIN_CONFIDENCE=0` and `MIN_COVERAGE=.95`. Compare `WEIGHTING=cm` and positive confidence thresholds. The join checks source labels, model digest and settings for learned calls, complete disjoint offspring, pedigrees, outcomes, score columns and dosage counts. Read `diagnostics.json`, then `estimates.json` → `models` → `pooled`. Inspect residual variation, coverage, exclusions and rank before interpreting any coefficient. The final component is the default baseline. Set `BASELINE=C1` to change it. Each coefficient, SE and confidence interval uses a 1.0 (100%) substitution for the baseline, holding other represented components fixed. A `COMPLETE` marker indicates execution, including potentially unidentifiable model rows. Review their individual statuses.

## 5. Scale only after the pilot

For sparse GLS, supply an independently verified plain-text KING-style table with header `ID1 ID2 PropIBD` and one row per unordered pair of children, including both sibling and cross-family pairs. Use the coefficient of relationship, about 0.5 for full siblings. The release kinship screen is incomplete for this use. Inspect [sparse model requirements](grm.md), thresholds, component sizes and estimated variances. The same fit can be added to a pilot first.

```bash
unset PILOT_MAX_PEOPLE PILOT_SEED
GRM=/workspace/private/relatedness/relatives.seg SPARSE_THRESH=.05 \
  TRAIN_PEOPLE=192 K_GRID="1 2 3 4" BATCH_PEOPLE=64 DECODE_PEOPLE=16 \
  bash scripts/workbench_pipeline.sh v9 "$RELEASE" "$MAP_ZIP" /workspace/private/height-admix-v9
```

Inspect `grm.json` in addition to the ordinary fit. Supplying `GRM` changes weak-edge handling during v9 roster formation. Use the two fits **within that run** to compare estimators on the same roster. Omit `GRM` for the stricter nuclear screen and ordinary fit alone. Do not average per-batch slopes.

The driver processes batches sequentially. Its split step uses one open file per batch, so check the file descriptor limit. Training holds a discovery matrix and copies in memory. Projection writes disk arrays and one compressed call row per marker and person. The run retains QC, phase and orientation artifacts. At 50,000 SNPs and 1,000 people there can be 50 million call rows. Benchmark runtime, memory and disk on the pilot, inspect the cost of genomic reads, and provision private scratch accordingly. Reduce `BATCH_PEOPLE` or `DECODE_PEOPLE` if needed. The latter controls the HMM memory buffer independently of the QC mask. Full-scale All of Us use remains unbenchmarked.

## 6. Use your own statistical VCF or a labeled reference

The generic entry point bypasses cloud and KING extraction. Place these files under one directory. Use tab-separated headers as shown, one common build, ascending numeric autosomes and one biallelic SNP per position. VCFs may end in `.vcf`, `.vcf.gz` or `.vcf.bgz`.

| File | Fields or contents |
|---|---|
| `raw.vcf` | Statistical phased GT for all candidate family members. |
| `samples.tsv` | `id birth_year role pass_qc y`, optional `age male`. Blank y for unmeasured parents. Use role `unknown` unless confirmed and QC values 0 or 1. |
| `pairs.tsv` | `i.s j.s kin ibd0`, optional `king`. Either measured IBD0 or blank IBD0 with native PO, FS or Dup/MZ classification. |
| `markers.tsv` | `chrom pos ref alt` after mask, LD and allele review. |
| `map.tsv` | `chrom pos cm`, with no extrapolation beyond map boundaries. |
| `train.vcf`, `unrelated.txt` | Harmonized independent training set. One unrelated sample ID per line, no header. |

```bash
K_GRID="1 2 3" bash scripts/workbench_pipeline.sh run runs/demo/input runs/refit
```

For [FLARE](local_ancestry.md), replace training inputs by a harmonized `reference.vcf` and headerless `reference.tsv` containing donor ID and panel name. Supply a single fixed compatible model across all batches. The driver disables EM and validates the resulting ordered GT against each corrected VCF. Record external model and panel hashes separately. Adapt the labels and model paths below. For `v9`, additionally set `PANEL` and `DONORS` to the respective reference paths.

```bash
LAI=flare SOURCES="A B" FLARE_JAR=/workspace/resources/flare.jar \
  FLARE_MODEL=/workspace/resources/fixed.model JAVA_HEAP=4g THREADS=1 \
  bash scripts/workbench_pipeline.sh run /workspace/private/labeled /workspace/private/ref-fit
```

Recheck confidence calibration using held-out transmissions, posterior calibration by chromosome and ancestry, donor changes, marker-density changes, source alignment and the loss of information in near-homogeneous families. Both ordinary and sparse intervals condition on inferred genotypes and ancestry. Neither propagates uncertainty in model discovery, phasing or local assignment.
