#!/usr/bin/env bash
# Compute pooled MAF and local transmission LD in the supplied family VCFs.
set -euo pipefail
[[ $# -ge 7 ]] || { echo "Usage: $0 RUN CHROM CUTOFF CHROM_WGS_VCF NEW_DIR PHENOTYPES TRAIT [COVARIATES...]" >&2; exit 2; }
if [[ -n "${WGS_REFERENCE_WEIGHTS+x}${DUO_HET_BELOW+x}" ]]; then
  echo "Unset WGS_REFERENCE_WEIGHTS and DUO_HET_BELOW. This workflow uses family VCF frequencies and transmission LD." >&2
  exit 2
fi
if [[ ! -s "$6" || ! -f "$6" ]]; then
  echo "Expected a phenotype file as argument 6. Remove the old MAF/LD table argument." >&2
  exit 2
fi
run=$(cd "$1" && pwd); chrom=$2; cm=$3; vcf=$4; out=$5; phen=$6; trait=$7; shift 7
scripts=$(cd "$(dirname "$0")" && pwd)
[[ -f "$vcf" ]] || { echo "Missing WGS VCF $vcf" >&2; exit 2; }
mkdir "$out"
awk -F '\t' -v c="$chrom" 'NR==1 {print; next} $1==c {print; hits++} END {if (hits!=1) exit 1}' \
  "$run/inputs/manifest.tsv" > "$out/manifest.tsv"
map=$(awk -F '\t' 'NR==2 {print $3}' "$out/manifest.tsv")
ln -s "$run/families.tsv" "$out/families.tsv"
ln -s "$run/genotyped.tsv" "$out/genotyped.tsv"
"${PYTHON:-python}" "$scripts/join_chromosomes.py" --manifest "$out/manifest.tsv" \
  --allow-subset --shards "$run/shards" --out "$out/joined"
if [[ -n "${PHASE_SCAFFOLD_LIST:-}" ]]; then
  # Use the corrected scaffold from the same chromosome as the joined origin intervals.
  printf '%s\n' "$run/shards/$chrom/$chrom.family.vcf.gz" > "$out/scaffold.list"
  export PHASE_SCAFFOLD_LIST="$out/scaffold.list"
fi
printf '%s\n' "$vcf" > "$out/wgs.list"
bash "$scripts/rerun_cutoff.sh" "$out" "$cm" "$out/matched" "$phen" "$trait" "$@"
bash "$scripts/wgs_ldms.sh" "$out" "$out/matched" "$out/wgs.list" "$map" "$out/wgs" "$phen" "$trait" "$@"
