#!/usr/bin/env bash
# Usage: bash wgs_ldms.sh RUN CUTOFF_DIR VCF_LIST MAF_LD_TSV MAP NEW_DIR PHENOTYPES TRAIT [COVARIATES...]
set -euo pipefail
[[ $# -ge 8 ]] || { echo "See WGS.md for inputs" >&2; exit 2; }
run=$1; fit=$2; list=$3; ref=$4; map=$5; out=$6; phen=$7; trait=$8; shift 8
phase=()
if [[ -n "${PHASE_SCAFFOLD_LIST:-}" ]]; then
  phase=(--phase-vcf)
  while IFS= read -r file || [[ -n "$file" ]]; do
    [[ -f "$file" ]] || exit 2
    phase+=("$file")
  done < "$PHASE_SCAFFOLD_LIST"
  origins="${WGS_ORIGINS:-$run/joined/origins.tsv}"
else
  origins="${WGS_ORIGINS:?Set WGS_ORIGINS to validated intervals in WGS copy order or supply PHASE_SCAFFOLD_LIST}"
fi
mkdir "$out"
vcfs=()
while IFS= read -r file || [[ -n "$file" ]]; do [[ -f "$file" ]] || exit 2; vcfs+=("$file"); done < "$list"
rdr=${SNIPAR_RDR:-snipar-rdr}
"$rdr" snp-grm --vcf "${vcfs[@]}" --pedigree "$run/families.tsv" --genotyped "$run/genotyped.tsv" \
  ${phase[@]+"${phase[@]}"} --origins "$origins" --map "$map" --mask "$run/joined/mask.tsv" \
  --maf-ld "$ref" --maf-breaks .001 .01 .10 --min-maf 0 --min-call-rate .99 --out "$out/kernels"
args=(--matrices "$out/kernels" --phenotypes "$phen" --trait "$trait" --covariates "$@" \
  --fitted-component-se --rare-bins maf1_ld_low maf1_ld_high maf2_ld_low maf2_ld_high \
  --component-se-probes "${COMPONENT_SE_PROBES:-256}" --common-bins maf3_ld_low maf3_ld_high maf4_ld_low maf4_ld_high --jackknife-groups 0 --work-dir "$out")
"$rdr" snp-fit "${args[@]}" --out "$out/wgs"
"$rdr" snp-fit "${args[@]}" --design "$fit/design.sqlite" --grm "$fit/diploid.npz" --out "$out/joint"
