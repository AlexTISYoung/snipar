#!/usr/bin/env bash
# Reuse the primary family roster and pooled genome-wide MAF/LD annotation.
set -euo pipefail
[[ $# -ge 8 ]] || { echo "Usage: $0 RUN CHROM CUTOFF CHROM_WGS_VCF POOLED_MAF_LD NEW_DIR PHENOTYPES TRAIT [COVARIATES...]" >&2; exit 2; }
run=$(cd "$1" && pwd); chrom=$2; cm=$3; vcf=$4; ref=$5; out=$6; phen=$7; trait=$8; shift 8
scripts=$(cd "$(dirname "$0")" && pwd)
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
bash "$scripts/wgs_ldms.sh" "$out" "$out/matched" "$out/wgs.list" "$ref" "$map" "$out/wgs" "$phen" "$trait" "$@"
