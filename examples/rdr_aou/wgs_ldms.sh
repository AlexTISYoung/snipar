#!/usr/bin/env bash
# bash wgs_ldms.sh RUN CUTOFF_DIR VCF_LIST MAF_LD_TSV MAP NEW_DIR PHENOTYPES TRAIT [COVARIATES...]
set -euo pipefail
[[ $# -ge 8 ]] || { echo "See WGS.md for inputs" >&2; exit 2; }
run=$1; fit=$2; list=$3; ref=$4; map=$5; out=$6; phen=$7; trait=$8; shift 8
rdr=${SNIPAR_RDR:-snipar-rdr}
phase=()
if [[ -n "${PHASE_SCAFFOLD_LIST:-}" ]]; then
  [[ -z "${WGS_ORIGINS:-}" ]] || { echo "Choose a scaffold or WGS orientations, not both" >&2; exit 2; }
  phase=(--phase-vcf)
  while IFS= read -r file || [[ -n "$file" ]]; do
    [[ -f "$file" ]] || { echo "Missing scaffold input" >&2; exit 2; }
    phase+=("$file")
  done < "$PHASE_SCAFFOLD_LIST"
  origins="$run/joined/origins.tsv"
else
  origins="${WGS_ORIGINS:?Set WGS_ORIGINS to validated intervals in WGS copy order or supply PHASE_SCAFFOLD_LIST}"
fi
vcfs=()
while IFS= read -r file || [[ -n "$file" ]]; do
  [[ -f "$file" ]] || { echo "Missing WGS VCF" >&2; exit 2; }
  vcfs+=("$file")
done < "$list"
[[ ${#vcfs[@]} -ge 1 ]] || { echo "Empty VCF list" >&2; exit 2; }
if [[ -n "${PHASE_SCAFFOLD_LIST:-}" && ${#phase[@]} -ne $((1+${#vcfs[@]})) ]]; then
  echo "Each WGS chromosome needs a corresponding phase scaffold" >&2
  exit 2
fi
for file in "$fit/design.sqlite" "$origins" "$ref" "$phen"; do
  [[ -s "$file" ]] || { echo "Missing required input $file" >&2; exit 2; }
done
map_args=()
if [[ "$map" != default && "$map" != . ]]; then
  # SNIPar expands @ once it knows which chromosomes the VCFs contain.
  [[ "$map" == *@* || -s "$map" ]] || { echo "Missing map $map" >&2; exit 2; }
  map_args=(--map "$map")
fi
mkdir "$out"
bash "$(dirname "$0")/marker_grm.sh" "$run" "$fit"
"$rdr" plan --pedigree "$run/families.tsv" --genotyped "$run/genotyped.tsv" \
  --phenotypes "$phen" --traits "$trait" --covariates "$@" --mask "$run/joined/mask.tsv" \
  --origins "$run/joined/origins.tsv" --bins 8 --tile-mib "${SNP_TILE_MIB:-512}" --out "$out/plan.json"
build=(--transmission-qc)
if [[ "${WGS_REFERENCE_WEIGHTS:-0}" == 1 ]]; then build+=(--reference-weights); fi
if [[ -n "${DUO_HET_BELOW:-}" ]]; then build+=(--duo-het-below "$DUO_HET_BELOW"); fi
inputs=(--vcf "${vcfs[@]}" --pedigree "$run/families.tsv" --genotyped "$run/genotyped.tsv" \
  ${phase[@]+"${phase[@]}"} --origins "$origins" ${map_args[@]+"${map_args[@]}"} --mask "$run/joined/mask.tsv" \
  --maf-ld "$ref" --maf-breaks .001 .01 .10 --min-maf 0 --min-call-rate .99 \
  "${build[@]}")
if [[ "${RHE_PILOT_ONLY:-0}" == 1 ]]; then
  if [[ -n "${DISTANCE_COVARIATES:-}${VARIANCE_COVARIATES:-}" ]]; then
    echo "The randomized pilot uses between-family marker scores only. Use the exact pipeline for variance or distance adjustment." >&2
    exit 2
  fi
  rhe_options=(--ibd-anchor "${WGS_IBD_ANCHOR:-joint12-native}")
  case "${RHE_FITTED_SE:-1}" in
    1) rhe_options+=(--component-se-probes "${COMPONENT_SE_PROBES:-128}" \
         --component-se-seed "${COMPONENT_SE_SEED:-87131}") ;;
    0) rhe_options+=(--working-se) ;;
    *) echo "RHE_FITTED_SE must be 0 or 1" >&2; exit 2 ;;
  esac
  "$rdr" snp-rhe "${inputs[@]}" --phenotypes "$phen" --pheno "$trait" --covariates "$@" \
    --design "$fit/design.sqlite" --grm "$fit/diploid.npz" --between-only --also-snp-only \
    --rare-bins maf1_ld_low maf1_ld_high maf2_ld_low maf2_ld_high \
    --common-bins maf3_ld_low maf3_ld_high maf4_ld_low maf4_ld_high \
    --probes "${RHE_PROBES:-128}" --seed "${RHE_SEED:-81721}" ${rhe_options[@]+"${rhe_options[@]}"} --out "$out/randomized"
  echo "Randomized pilot only. Check numerical_se and any fitted component trace errors. Confirm against an exact fit." >&2
  exit 0
fi
opts=()
if [[ -n "${SNP_BUFFER_MIB:-}" ]]; then opts+=(--buffer-mib "$SNP_BUFFER_MIB"); fi
case "${SPARSE_UPDATES:-auto}" in
  auto) ;;
  1) opts+=(--sparse-updates) ;;
  0) opts+=(--no-sparse-updates) ;;
  *) echo "SPARSE_UPDATES must be auto, 0 or 1" >&2; exit 2 ;;
esac
"$rdr" snp-grm "${inputs[@]}" ${opts[@]+"${opts[@]}"} --out "$out/kernels"
bash "$(dirname "$0")/wgs_fit.sh" "$fit" "$out/kernels" "$out/joint" "$phen" "$trait" "$@"
