# Build a FLARE reference from anonymous discovery components

Use `pgs.py --transmission learn-panel` when a discovery model has well-separated anonymous components and independent candidate donors. The [panel builder](../../../snipar/wfadmix/panel.py) assigns whole diploid donors to copying panels for FLARE. It uses no known population labels. Its assignments can be poor if discovery samples are admixed or a source is missing. They give no evidence of any individual's social or geographic identity.

The [learned model](learned.md) and the FLARE copying model have separate roles. Discovery supplies one component key across chromosomes. FLARE uses phased donor haplotypes to account for local linkage disequilibrium. The downstream phenotype analysis retains eligible relatives regardless of their individual mixture proportions. The membership threshold applies only to candidate donors.

## 1. Separate the rosters and fit the discovery model

Keep three unrelated sets apart before fitting. The first contains discovery donors. The second is an independent calibration sample with realistic ancestry mosaics and adequate representation of each component. The third contains the analysis families, who may be related to one another. Exclude overlaps, duplicates, relatives between sets and shared samples under alternative IDs. Screen relatedness independently of outcomes. Inside the Workbench keep all data, model files, rosters, counts and logs private.

From `examples/wfadmix`, set `d` to a private working directory, set `grid` to its discovery grid, and use fresh output paths. An existing `model/model.npz` from the same grid can be reused. The [Workbench driver](workbench_pipeline.md) produces `grid/phased.vcf`, `grid/map.tsv` and `grid/unrelated.txt` in its discovery run. Set aside calibration samples before discovery. If using a wider VCF, pass only the discovery roster to both commands. Roster files have one ID per line, no header.

```bash
set -euo pipefail
umask 077
d=/workspace/private/anon
grid="$d/grid"
pgs.py --transmission learn fit --vcf "$grid/phased.vcf" --map "$grid/map.tsv" \
  --unrelated "$grid/unrelated.txt" --k 1 2 3 4 --out "$d/model"
pgs.py --transmission learn-panel --model "$d/model/model.npz" \
  --vcf "$grid/phased.vcf" --map "$grid/map.tsv" --unrelated "$grid/unrelated.txt" \
  --min-membership .60 --min-donors 10 --out "$d/panel"
cat "$d/panel/diagnostics.json"
```

The inputs must have the exact model grid and allele order, including chromosome spelling, one-based position and cM. Require sorted PASS biallelic autosomal SNPs with complete chromosome-wide phased GTs. Apply all sample, variant and genotype QC upstream. The model stores no individual roster. Omitting `--unrelated` offers every VCF sample for selection. The panel builder cannot establish whether those individuals are independent.

For each candidate estimate genome-wide mixtures q by 35 EM updates on diploid genotype counts, starting from equal weights and holding model frequencies fixed. Retain the person if max(q) meets the threshold and assign both haplotypes to its maximizing Ck. Values must exceed 0.5 and be at most 1. The default floor is ten diploid donors per component. Two is the minimum configurable count. These are execution checks. They do not guarantee a sufficient reference. A model with only one component or too few qualifying donors stops without publishing a panel. Inspect discovery stability, subgroup counts and donor transfer before considering a more permissive threshold.

| Output | Contents |
|---|---|
| `reference.vcf.gz` | Ordinary gzip VCF with selected IDs, chromosomes, alleles and phased GT. The exporter strips sample metadata, site IDs, QUAL, INFO and other FORMAT fields. Use BGZF recompression before any independent indexing. |
| `reference.tsv` | Headerless donor ID and panel label in VCF order. |
| `sources.txt` | Space-separated C1 through CK for the Workbench driver. |
| `diagnostics.json` | Aggregate thresholds and counts, model and file digests. No participant IDs or individual memberships. |

## 2. Calibrate the FLARE copying model once

Supply a vetted FLARE jar via `FLARE_JAR` and Java via `JAVA` or PATH. No executable is included here. Use a separate `calibration.vcf` with the same grid, sorted phased GT, map, REF and ALT. Validate the panel and calibration rosters independently. The zero internal MAC/MAF cutoffs below assume filtering and harmonization already took place. The generation value is an initial guess in the EM run.

```bash
awk 'NR>1 {print $1, ".", $3, $2}' "$grid/map.tsv" > "$d/analysis.map"
export FLARE_JAR=/workspace/resources/flare.jar
"${JAVA:-java}" -Xmx4g -jar "$FLARE_JAR" gt="$d/calibration.vcf" \
  ref="$d/panel/reference.vcf.gz" ref-panel="$d/panel/reference.tsv" \
  map="$d/analysis.map" out="$d/cal" gen=8 em=true probs=true \
  min-maf=0 min-mac=0 nthreads=1 seed=2418
test -s "$d/cal.model"
pgs.py --transmission lai convert --input "$d/cal.anc.vcf.gz" \
  --phased "$d/calibration.vcf" --out "$d/cal.calls.tsv.gz"
```

Check the model's ancestry names, reference names, generations estimate, mixture and copying matrix. Compare inferred tract lengths and switch counts across chromosomes, masks, K, independent donor draws and membership thresholds. A calibration set dominated by a single ancestry can yield implausibly low generation estimates and long inferred segments. Revisit a missing component, short map, erroneous phase or weak discovery model before interpreting a fit. Smoke tests can exercise the commands while yielding poor calibration.

## 3. Apply the same model to every batch

For a mounted v9 release, use the [private pilot setup](workbench_pipeline.md), including the release, map and billing variables. Check that the candidate families have no overlap with the full discovery and calibration rosters. Match the genomic build, analysis mask and marker density to the discovery run. Use the same pilot cohort selection seeds to compare the frequency model and FLARE.

```bash
export PANEL="$d/panel/reference.vcf.gz" DONORS="$d/panel/reference.tsv"
export FLARE_MODEL="$d/cal.model" SOURCES="$(cat "$d/panel/sources.txt")"
LAI=flare PILOT_MAX_PEOPLE=1000 BATCH_PEOPLE=64 \
  bash scripts/workbench_pipeline.sh v9 "$RELEASE" "$MAP_ZIP" "$d/flare-pilot"
```

Alternatively, for a prepared query directory with `samples.tsv`, `pairs.tsv`, `markers.tsv`, `map.tsv` and `raw.vcf`, link the two panel files into that directory under their original filenames and run the generic interface. Use absolute panel paths and a query directory with no previous reference files.

```bash
ln -s "$PANEL" "$d/query/reference.vcf.gz"
ln -s "$DONORS" "$d/query/reference.tsv"
LAI=flare bash scripts/workbench_pipeline.sh run "$d/query" "$d/flare-fit"
```

The driver corrects pedigree phase, runs FLARE with the frozen model and `em=false`, verifies the ordered GT against the corrected VCF, scores transmissions and fits the [within-family estimator](estimator.md). Record the panel, model and executable hashes with the run. Validate against held-out phase and ancestry evidence. Compare a vetted labeled panel if available. Whole-donor assignment can place minority tracts in the wrong panel. LD can inflate apparent component support, and copying can propagate donor-label errors. Refit after donor changes and interpret coefficients as contrasts between the inferred components.
