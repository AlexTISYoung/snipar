#!/usr/bin/env bash
# Start with a verified pedigree or an already phased, locally prepared panel.
# One protocol and phenotype per result directory. No uploads or deletions.
set -euo pipefail
umask 077
if [[ $# -lt 6 ]]; then
  echo "Usage: bash run_site.sh inventory|pilot|genome COHORT ANALYSIS INPUT OUTPUT TRAIT [COVARIATES ...]" >&2
  exit 2
fi
stage=$1; cohort=$2; analysis=$3; src=$4; out=$5; trait=$6
shift 6
case "$stage" in inventory|pilot|genome) ;; *) echo "Invalid stage" >&2; exit 2 ;; esac
command_path=${SNIPAR_RDR:-snipar-rdr}
if ! command -v "$command_path" >/dev/null; then
  echo "Activate the snipar environment or set SNIPAR_RDR to the executable" >&2
  exit 2
fi
ped=${PEDIGREE:-$src/pedigree.tsv}
gen=${GENOTYPED:-$src/genotyped.tsv}
phe=${PHENOTYPES:-$src/phenotypes.tsv}
mapdir=${MAP_DIR:-$src}
for file in "$ped" "$gen" "$phe"; do
  [[ -s "$file" ]] || { echo "Missing a required pedigree, genotyped ID or phenotype table" >&2; exit 2; }
done
shared=(--pedigree "$ped" --genotyped "$gen")
preflight=(--sib-correlation "${SIB_R:-0.30}" --sibling-ibd-sd "${SIB_IBD_SD:-0.037}")
if [[ -n "${EFFECTIVE_MARKERS:-}" ]]; then preflight+=(--effective-markers "$EFFECTIVE_MARKERS"); fi
if [[ -n "${IBD_RATE:-}" ]]; then preflight+=(--ibd-information-per-million "$IBD_RATE"); fi
if [[ "$stage" != inventory ]]; then
  shared+=(--mask "$mapdir/mask.tsv")
  [[ ! -s "$mapdir/origins.tsv" ]] || shared+=(--origins "$mapdir/origins.tsv")
fi
mkdir -p "$(dirname "$out")"
mkdir "$out"
"$command_path" plan "${shared[@]}" "${preflight[@]}" --phenotypes "$phe" \
  --traits "$trait" --covariates "$@" --out "$out/plan.json"
report=(report --plan "$out/plan.json" --cohort "$cohort" --analysis "$analysis"
        --scope "$stage" --trait "$trait" --out "$out/local-review.json")
if [[ "$stage" != inventory ]]; then
  design=${DESIGN:-$out/design.sqlite}
  if [[ -z "${DESIGN:-}" ]]; then
    build=(design "${shared[@]}" --hbd "$mapdir/hbd.tsv.gz" \
      --segments "$mapdir/segments.tsv.gz" --out "$design")
    if [[ -s "$mapdir/sibling_states.tsv.gz" ]]; then
      build+=(--sibling-states "$mapdir/sibling_states.tsv.gz")
    fi
    "$command_path" "${build[@]}"
  else
    [[ -s "$design" ]] || { echo "Missing DESIGN" >&2; exit 2; }
  fi
  solver=${CONTRAST_SOLVER:-auto}
  if [[ "${LANCZOS:-0}" == 1 ]]; then solver=lanczos; fi
  if [[ -n "${MARKER_PREFIX:-}" ]]; then
    if [[ "$solver" == lanczos ]]; then
      echo "A matched marker report requires the exact IBD operator. Unset LANCZOS and CONTRAST_SOLVER." >&2
      exit 2
    fi
    solver=exact
  fi
  fit_options=()
  if [[ -n "${MARKER_PREFIX:-}" ]]; then fit_options+=(--one-step); fi
  if [[ -n "${POPULATION_PREVALENCE:-}" ]]; then fit_options+=(--population-prevalence "$POPULATION_PREVALENCE"); fi
  if [[ -n "${POPULATION_PREVALENCES:-}" ]]; then fit_options+=(--population-prevalences "$POPULATION_PREVALENCES"); fi
  if [[ "${NO_LIABILITY:-0}" == 1 ]]; then fit_options+=(--no-liability); fi
  if [[ "${REPORT_LIABILITY:-0}" == 1 ]]; then report+=(--include-liability); fi
  "$command_path" joint12 ${fit_options[@]+"${fit_options[@]}"} --contrast-solver "$solver" --design "$design" --phenotypes "$phe" --trait "$trait" \
    --covariates "$@" --interval-se working --jackknife-groups 0 --out "$out/ibd"
  report+=(--ibd "$out/ibd")
  if [[ -n "${MARKER_PREFIX:-}" ]]; then
    report+=(--markers "$MARKER_PREFIX" --marker-weights "${MARKER_WEIGHTS:-standard}")
  fi
fi
"$command_path" "${report[@]}"
