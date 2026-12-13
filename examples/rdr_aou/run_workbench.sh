#!/usr/bin/env bash
# Run the complete height example in a controlled workspace, or set RUN_THROUGH=segments
# for the genotype-only stages. All paths below can be absolute or relative to launch.
set -euo pipefail
if [[ $# != 2 && $# != 3 ]]; then
  echo 'Usage: run_workbench.sh MOUNTED_V9_RELEASE [GRCh38_MAP.zip] NEW_OUTPUT_DIRECTORY' >&2
  exit 2
fi
aou="$(cd "$(dirname "$0")" && pwd)"
release="$1"; out="${!#}"
py="${PYTHON:-python}"
rdr="${SNIPAR_RDR:-snipar-rdr}"
end="${RUN_THROUGH:-fit}"
[[ "$end" == fit || "$end" == segments ]] || { echo "RUN_THROUGH must be fit or segments" >&2; exit 2; }
[[ ! -e "$out" ]] || { echo "Choose a new output directory for this run" >&2; exit 2; }
mkdir -p "$out/scratch"
opts=(--release "$release" --out "$out/inputs" --pcs "${N_PCS:-10}")
if [[ $# == 3 ]]; then opts+=(--map-zip "$2"); fi
if [[ -n "${PILOT_MAX_PEOPLE:-}" ]]; then
  opts+=(--pilot-max-people "$PILOT_MAX_PEOPLE" --pilot-seed "${PILOT_SEED:-20261203}")
fi
if [[ -n "${OMOP_ROWS:-}" ]]; then opts+=(--omop-rows "$OMOP_ROWS"); fi
"$py" "$aou/v9_height.py" "${opts[@]}"
kin="$release/wgs/short_read/snpindel/aux/relatedness/samples_relatedness.tsv"
manifest="$out/inputs/manifest.tsv"
bash "$aou/relationship_qc.sh" "$manifest" "$out/inputs/candidates.txt" "$out/king" "$kin"
"$py" "$aou/workbench_inputs.py" pedigree --king "$out/king/relationships.kin0" \
  --agesex "$out/inputs/agesex.tsv" --ids "$out/inputs/candidates.txt" --kinship "$kin" \
  --out "$out/families.tsv" --genotyped "$out/genotyped.tsv"
cov=(age male)
for ((i=1; i<=${N_PCS:-10}; i++)); do cov+=("pc$i"); done
"$rdr" plan --pedigree "$out/families.tsv" --genotyped "$out/genotyped.tsv" \
  --phenotypes "$out/inputs/phenotypes.tsv" --traits y --covariates "${cov[@]}" --out "$out/family_plan.json"
while IFS=$'\t' read -r chrom vcf map scaffold; do
  [[ "$chrom" == chrom ]] && continue
  bash "$aou/call_chromosome.sh" "$manifest" "$chrom" "$out/genotyped.tsv" "$out/families.tsv" "$out/shards"
done < "$manifest"
"$py" "$aou/join_chromosomes.py" --manifest "$manifest" --shards "$out/shards" --out "$out/joined"
[[ "$end" == segments ]] && exit 0
hbd="$out/joined/hbd.tsv.gz"
[[ -f "$hbd" ]] || { echo "The joint12 common-mask analysis requires HBD output on every chromosome" >&2; exit 2; }
pair_flags=()
case "${PACK_PAIRS:-auto}" in
  1) pair_flags+=(--pack-pairs) ;;
  0) pair_flags+=(--no-pack-pairs) ;;
  auto) ;;
  *) echo "PACK_PAIRS must be auto, 0 or 1" >&2; exit 2 ;;
esac
"$rdr" design ${pair_flags[@]+"${pair_flags[@]}"} --hbd "$hbd" --pedigree "$out/families.tsv" --genotyped "$out/genotyped.tsv" \
  --segments "$out/joined/segments.tsv.gz" --mask "$out/joined/mask.tsv" \
  --sibling-states "$out/joined/sibling_states.tsv.gz" --origins "$out/joined/origins.tsv" --out "$out/design.sqlite"
if [[ "${RUN_LEGACY_FIT:-0}" == 1 ]]; then
  "$rdr" fit --design "$out/design.sqlite" --phenotypes "$out/inputs/phenotypes.tsv" \
  --trait y --covariates "${cov[@]}" --out "$out/height"
fi
if [[ "${BUILD_MARKER_GRM:-0}" == 1 ]]; then bash "$aou/marker_grm.sh" "$out" "$out"; fi
uncertainty=(--interval-se "${INTERVAL_SE:-working}")
uncertainty+=(--jackknife-groups "${JACKKNIFE_GROUPS:-0}")
"$rdr" joint12 --contrast-solver "${CONTRAST_SOLVER:-auto}" --design "$out/design.sqlite" \
  --phenotypes "$out/inputs/phenotypes.tsv" --trait y --covariates "${cov[@]}" \
  --duo-trio-denominator "${DUO_TRIO_DENOMINATOR:-qr}" "${uncertainty[@]}" --out "$out/height_joint12"
