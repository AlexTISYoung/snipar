#!/usr/bin/env bash
# One public trait code per local column. Keep fit/ and restart files local.
set -euo pipefail
umask 077
if [[ $# -lt 6 ]]; then
  echo "Usage: bash run_pairs.sh inventory|pilot|genome COHORT ANALYSIS INPUT OUTPUT NAMES [COVARIATES ...]" >&2
  exit 2
fi
stage=$1; study=$2; protocol=$3; src=$4; out=$5; names=$6
shift 6
case "$stage" in inventory|pilot|genome) ;; *) echo "Invalid stage" >&2; exit 2 ;; esac
cli=${SNIPAR_RDR:-snipar-rdr}
phe=${PHENOTYPES:-$src/phenotypes.tsv}
command -v "$cli" >/dev/null || { echo "Activate snipar or set SNIPAR_RDR first" >&2; exit 2; }
[[ -s "$names" && -s "$phe" ]] || { echo "Provide names and phenotype files" >&2; exit 2; }
traits=()
{
  IFS= read -r header
  [[ ${header%$'\r'} == $'local\ttrait' ]] || { echo "Use tab-separated local and trait columns" >&2; exit 2; }
  while IFS=$'\t' read -r column label || [[ -n "$column" ]]; do
    [[ -n "$column" && -n "$label" ]] || { echo "Empty trait mapping" >&2; exit 2; }
    traits+=("$column")
  done
} < "$names"
(( ${#traits[@]} >= 2 )) || { echo "Supply two or more trait mappings" >&2; exit 2; }
report=(snp-rg-report --cohort "$study" --analysis "$protocol" --names "$names"
        --scope "$stage" --out "$out/local-review" --min-n "${MIN_N:-0}")
mkdir -p "$(dirname "$out")"
mkdir "$out"
if [[ "$stage" == inventory ]]; then
  model=(--trait-pairs)
  if [[ -n "${EFFECTIVE_MARKERS:-}" ]]; then model+=(--effective-markers "$EFFECTIVE_MARKERS"); fi
  if [[ -n "${RG_MODEL:-}" ]]; then
    read -r -a assumption <<< "$RG_MODEL"
    [[ "${#assumption[@]}" == 4 && "${#traits[@]}" == 2 && -n "${EFFECTIVE_MARKERS:-}" ]] ||
      { echo "Use RG_MODEL='H2_1 H2_2 RG RP' for two traits with EFFECTIVE_MARKERS" >&2; exit 2; }
    model+=(--rg-model "${assumption[@]}")
  fi
  "$cli" plan --genotyped "${GENOTYPED:-$src/genotyped.tsv}" --pedigree "${PEDIGREE:-$src/pedigree.tsv}" \
    --phenotypes "$phe" --traits "${traits[@]}" --covariates "$@" \
    --sib-correlation "${SIB_R:-0.30}" "${model[@]}" --out "$out/plan.json"
  report+=(--plan "$out/plan.json")
else
  fit=(snp-rg --matrices "${MATRICES:?Set MATRICES to a local snp-grm bundle}" --phenotypes "$phe"
       --between-only --target "${TARGET:-snp_sum}" --seed "${TRACE_SEED:-1729}" --out "$out/fit")
  if [[ -n "${POPULATION_PREVALENCES:-}" ]]; then fit+=(--population-prevalences "$POPULATION_PREVALENCES"); fi
  if [[ "${NO_LIABILITY:-0}" == 1 ]]; then fit+=(--no-liability); fi
  if [[ "${REPORT_LIABILITY:-0}" == 1 ]]; then report+=(--liability); fi
  if [[ -n "${TRACE_PROBES:-}" ]]; then fit+=(--trace-probes "$TRACE_PROBES"); fi
  if [[ -n "${TILE_MIB:-}" ]]; then fit+=(--tile-mib "$TILE_MIB"); fi
  if [[ -n "${PROBE_MIB:-}" ]]; then fit+=(--probe-buffer-mib "$PROBE_MIB"); fi
  if [[ -n "${PAIRS:-}" ]]; then fit+=(--pairs "$PAIRS"); else fit+=(--traits "${traits[@]}"); fi
  if (( $# )); then fit+=(--covariates "$@"); fi
  if [[ -n "${DESIGN:-}" || -n "${GRM:-}" ]]; then
    fit+=(--design "${DESIGN:?Set both DESIGN and GRM}" --grm "${GRM:?Set both DESIGN and GRM}")
  fi
  if [[ -n "${RESTART:-}" ]]; then fit+=(--checkpoint-dir "$RESTART"); fi
  "$cli" "${fit[@]}"
  report+=(--fit "$out/fit")
fi
"$cli" "${report[@]}"
