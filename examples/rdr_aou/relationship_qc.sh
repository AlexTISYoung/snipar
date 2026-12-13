#!/usr/bin/env bash
# Infer full-sib and parent-child edges for relatives found by AoU PC-Relate.
# Inputs: phased-VCF manifest, candidates (one ID/line), new run dir, optional v9 PC-Relate TSV.
# TOOL env names can point to approved Workbench installations.
set -euo pipefail
manifest="$1"; ids="$2"; out="$3"
bcf="${BCFTOOLS:-bcftools}"; plink="${PLINK2:-plink2}"; king="${KING:-king}"
if [[ -e "$out" ]]; then echo "Choose a new KING output directory: $out" >&2; exit 2; fi
mkdir -p "$out"
: > "$out/chromosomes.list"
while IFS=$'\t' read -r chrom vcf map panel; do
  [[ "$chrom" != chrom ]] || continue
  if [[ -z "$panel" ]]; then panel="$map"; map=default; fi
  if [[ "$panel" == map && ( "$map" == default || "$map" == . ) ]]; then
    echo "Supply a separate SNP scaffold with the bundled map" >&2
    exit 2
  fi
  if [[ "$panel" == map ]]; then
    awk -v c="$chrom" '$1==c {print $1"\t"$4}' "$map" > "$out/$chrom.scaffold.tsv"
    panel="$out/$chrom.scaffold.tsv"
  fi
  targets=()
  if [[ "$panel" != all ]]; then targets=(-T "$panel"); fi
  "$bcf" view -r "$chrom" ${targets[@]+"${targets[@]}"} -S "$ids" -m2 -M2 -v snps -Ou "$vcf" |
    "$bcf" view -q 0.05:minor -e 'F_MISSING>0' -Ou |
    "$bcf" norm -d all -Oz -o "$out/$chrom.vcf.gz"
  "$bcf" index -ft "$out/$chrom.vcf.gz"
  echo "$out/$chrom.vcf.gz" >> "$out/chromosomes.list"
done < "$manifest"
"$bcf" concat -f "$out/chromosomes.list" -Oz -o "$out/cohort.vcf.gz"
"$plink" --vcf "$out/cohort.vcf.gz" --double-id --set-all-var-ids '@:#:$r:$a' --maj-ref force --make-bed --out "$out/panel"
if [[ $# -ge 4 ]]; then
  script_dir="$(cd "$(dirname "$0")" && pwd)"
  "${PYTHON:-python}" "$script_dir/king_batches.py" --bfile "$out/panel" --ids "$ids" \
    --kinship "$4" --prefix "$out/relationships" --plink2 "$plink" --king "$king" \
    --batch-size "${KING_BATCH_SIZE:-1000}"
else
  opts=()
  if [[ "${KING_NOSCREEN:-auto}" == 1 || ( "${KING_NOSCREEN:-auto}" == auto && "$(wc -l < "$ids")" -le 2000 ) ]]; then
    opts=(--noscreen 1)
  fi
  "$king" -b "$out/panel.bed" --related --degree 1 ${opts[@]+"${opts[@]}"} --prefix "$out/relationships"
  if [[ ! -s "$out/relationships.kin0" ]]; then
    echo "KING returned no relationship table. Supply the v9 kinship TSV as fourth argument for unscreened family batches." >&2
    exit 1
  fi
fi
