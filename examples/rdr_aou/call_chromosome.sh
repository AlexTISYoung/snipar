#!/usr/bin/env bash
# Run on a Controlled Tier Workbench VM. See README.md for inputs.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
py="${PYTHON:-python}"
bcf="${BCFTOOLS:-bcftools}"
java="${JAVA:-java}"
if [[ $# -ne 5 ]]; then
  echo 'Usage: call_chromosome.sh MANIFEST CONTIG GENOTYPED.tsv FAMILIES.tsv SHARD_DIRECTORY' >&2
  exit 2
fi
manifest="$1"; chrom="$2"; typed="$3"; pedigree="$4"; dest="$5"
readarray_compat=$(awk -F '\t' -v c="$chrom" '$1==c {if(NF==3)print $1"\t"$2"\tdefault\t"$3; else if(NF==4 && $4!="")print $1"\t"$2"\t"($3==""?"default":$3)"\t"$4; else exit 1; n++} END {if(n!=1)exit 1}' "$manifest")
IFS=$'\t' read -r chr vcf map scaffold <<<"$readarray_compat"
mkdir -p "$dest"
if [[ -e "$dest/$chrom" ]]; then echo "Chromosome already published in this run directory" >&2; exit 1; fi
tmp=$(mktemp -d "$dest/.$chrom.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
awk 'NR>1 {print $1}' "$typed" >"$tmp/ids"
if [[ "$map" == default || "$map" == . ]]; then
  if [[ "$scaffold" == map ]]; then
    echo 'The bundled map is sparse. Provide a SNP scaffold or use all for a prefiltered panel.' >&2
    exit 2
  fi
  map="$tmp/common.map"
  "$py" -m snipar.map_panel export --chrom "$chrom" --out "$map"
fi
if [[ "$scaffold" == "map" ]]; then
  # Appropriate for dense variant-based maps. Sparse recombination maps require a separate panel.
  awk -v c="$chr" '$1==c {print $1"\t"$4}' "$map" >"$tmp/scaffold.tsv"
  scaffold="$tmp/scaffold.tsv"
fi
# Restrict to the observed map support. A tab-delimited, 1-based two-column
# SNP scaffold can be supplied for a sparse interpolation map.
region=$(awk -v c="$chr" '$1==c {if(!n++)a=$4; b=$4} END {if(n<2)exit 1; print c":"a"-"b}' "$map")
# The second manifest column accepts indexed VCF or phased BGEN. In the
# latter case stream the requested scaffold only, preserving both copy slots.
extract_scaffold() {
  if [[ "$vcf" == *.bgen ]]; then
    local span="${region#*:}"
    "$py" -m snipar.rdr_bgen --bgen "$vcf" --chrom "$chrom" --ids "$tmp/ids" \
      --scaffold "$scaffold" --lo "${span%-*}" --hi "${span#*-}" |
      "$bcf" view -Ou -
  else
    local targets=()
    if [[ "$scaffold" != all ]]; then targets=(-T "$scaffold"); fi
    "$bcf" view -r "$region" ${targets[@]+"${targets[@]}"} -S "$tmp/ids" -v snps -m2 -M2 -Ou "$vcf"
  fi
}
extract_scaffold |
  "$bcf" view -q "${MIN_MAF:-0.01}:minor" -e 'F_MISSING>0' -Ou |
  "$bcf" norm -d all -Oz -o "$tmp/$chrom.vcf.gz"
# Sibling states use the filtered release phase. Native snipar uses the typed
# parents in its own parent-aware step; both callers see the same genotypes.
sibling_args=()
if [[ -n "${IBD_REFERENCE:-}" ]]; then sibling_args+=(--ibd-reference "$IBD_REFERENCE"); fi
case "${SIBLING_SEX_AVERAGED:-0}" in
  0) ;;
  1) sibling_args+=(--sex-averaged) ;;
  *) echo 'SIBLING_SEX_AVERAGED must be 0 or 1' >&2; exit 2 ;;
esac
if [[ -n "${PATERNAL_MAP:-}" ]]; then sibling_args+=(--paternal-map "$PATERNAL_MAP"); fi
if [[ -n "${MATERNAL_MAP:-}" ]]; then sibling_args+=(--maternal-map "$MATERNAL_MAP"); fi
case "${SIBLING_HBD:-auto}" in
  auto) sibling_args+=(--auto-hbd) ;;
  0) ;;
  1) sibling_args+=(--hbd) ;;
  *) echo "SIBLING_HBD must be auto, 0 or 1" >&2; exit 2 ;;
esac
"$py" "$here/sibling_ibd.py" ${sibling_args[@]+"${sibling_args[@]}"} --vcf "$tmp/$chrom.vcf.gz" --pedigree "$pedigree" \
  --map "$map" --chrom "$chrom" --bcftools "$bcf" --threads "${THREADS:-4}" \
  --min-maf "${MIN_MAF:-0.01}" --out "$tmp/$chrom" >"$tmp/$chrom.sibling_ibd.log"
origin_args=()
phase_mode="${FAMILY_PHASE:-duohmm}"
analysis_vcf="$tmp/$chrom.vcf.gz"
case "$phase_mode" in
  duohmm)
    origin_args=(--family-phased)
    analysis_vcf="$tmp/$chrom.family.vcf.gz"
    "$py" "$here/pedigree_phase.py" --vcf "$tmp/$chrom.vcf.gz" --pedigree "$pedigree" \
      --map "$map" --chrom "$chrom" --bcftools "$bcf" --duohmm "${DUOHMM:-duohmm}" \
      --out "$analysis_vcf" --qc "$tmp/$chrom.family_phase.json" --log "$tmp/$chrom.duohmm.log"
    ;;
  release) ;;  # Historical baseline for paired calibration.
  *) echo "FAMILY_PHASE must be duohmm or release" >&2; exit 2 ;;
esac
"$bcf" index -t "$analysis_vcf"
"$java" "-Xmx${JAVA_HEAP:-8g}" -jar "${HAP_IBD_JAR:?Set HAP_IBD_JAR}" \
  "gt=$analysis_vcf" "map=$map" "out=$tmp/$chrom" "nthreads=${THREADS:-4}" \
  "min-seed=${MIN_CM:-2}" "min-output=${MIN_CM:-2}" "min-markers=${MIN_MARKERS:-100}"
mask_args=()
if [[ -n "${CALLABLE_MASK:-}" ]]; then mask_args=(--callable-mask "$CALLABLE_MASK"); fi
"$py" "$here/workbench_inputs.py" chromosome --vcf "$analysis_vcf" \
  ${origin_args[@]+"${origin_args[@]}"} --map "$map" --chrom "$chrom" --pedigree "$pedigree" --ibd "$tmp/$chrom.ibd.gz" --hbd "$tmp/$chrom.hbd.gz" \
  --bcftools "$bcf" --sibling-support "$tmp/$chrom.sibling_support.tsv" --out "$tmp/$chrom" ${mask_args[@]+"${mask_args[@]}"}
if [[ "${SIBLING_HBD:-auto}" != 0 ]]; then
  "$py" "$here/sibling_ibd.py" integrate --chrom "$chrom" --out "$tmp/$chrom"
fi
# Publish only complete per-chromosome directories, never combine old/new shards.
if [[ -e "$dest/$chrom" ]]; then echo "Output $dest/$chrom exists. Use a new run directory." >&2; exit 1; fi
"$py" -c 'import os,sys; os.rename(sys.argv[1],sys.argv[2])' "$tmp" "$dest/$chrom"
trap - EXIT
