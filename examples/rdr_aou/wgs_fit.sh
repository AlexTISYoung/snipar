#!/usr/bin/env bash
# Refit any phenotype on an existing matched pooled WGS panel, without rebuilding genotypes.
set -euo pipefail
[[ $# -ge 5 ]] || { echo "Usage: $0 CUTOFF_DIR KERNELS OUT_PREFIX PHENOTYPES TRAIT [COVARIATES...]" >&2; exit 2; }
fit=$1; kernels=$2; out=$3; phen=$4; trait=$5; shift 5
rdr=${SNIPAR_RDR:-snipar-rdr}
options=(--ibd-anchor "${WGS_IBD_ANCHOR:-joint12-native}")
if [[ -n "${POPULATION_PREVALENCE:-}" ]]; then options+=(--population-prevalence "$POPULATION_PREVALENCE"); fi
if [[ -n "${POPULATION_PREVALENCES:-}" ]]; then options+=(--population-prevalences "$POPULATION_PREVALENCES"); fi
if [[ "${NO_LIABILITY:-0}" == 1 ]]; then options+=(--no-liability); fi
# Unadjusted marker distances can track differences in residual variance
# among families. The IBD anchor always includes sibling IBD information.
if [[ -n "${DISTANCE_COVARIATES:-}" ]]; then
  read -r -a names <<< "$DISTANCE_COVARIATES"
  options+=(--distance-covariates "${names[@]}")
elif [[ -z "${VARIANCE_COVARIATES:-}" ]]; then
  options+=(--between-only)
  echo "No family-background columns supplied. Using between-family marker scores with the full sibling-inclusive IBD anchor." >&2
fi
if [[ -n "${VARIANCE_COVARIATES:-}" ]]; then
  read -r -a vnames <<< "$VARIANCE_COVARIATES"
  options+=(--variance-covariates "${vnames[@]}")
fi
if [[ "${FITTED_SCORE_WEIGHTS:-0}" == 1 ]]; then
  options+=(--fitted-score-weights)
fi
if [[ -n "${SNP_TILE_MIB:-}" ]]; then options+=(--tile-mib "$SNP_TILE_MIB"); fi
if [[ -n "${SNP_PROBE_MIB:-}" ]]; then options+=(--probe-buffer-mib "$SNP_PROBE_MIB"); fi
"$rdr" snp-fit --matrices "$kernels" --phenotypes "$phen" --trait "$trait" --covariates "$@" \
  --design "$fit/design.sqlite" --grm "$fit/diploid.npz" --compressed-working-gram \
  --also-snp-only --jackknife-groups 0 \
  --fitted-component-se --fitted-total --component-covariance "${COMPONENT_COVARIANCE:-phenotype}" \
  --rare-bins maf1_ld_low maf1_ld_high maf2_ld_low maf2_ld_high \
  --common-bins maf3_ld_low maf3_ld_high maf4_ld_low maf4_ld_high \
  --component-se-probes "${COMPONENT_SE_PROBES:-256}" --component-se-seed "${COMPONENT_SE_SEED:-87131}" \
  "${options[@]}" --out "$out"
