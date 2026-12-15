#!/usr/bin/env bash
# Entirely synthetic demo. Relative output paths are resolved from the caller.
set -euo pipefail
scripts="$(cd "$(dirname "$0")" && pwd)"
source "$scripts/transmission.sh"
base="$(dirname "$scripts")"
out=${1:-runs}
"$py" "$base/run.py" workbench demo --out "$out/example"
p="$out/example/prepared"
rel=(--king "$out/example/king.kin0" --agesex "$out/example/agesex.txt")
trait=(--phenofile "$out/example/phenotype.txt" --scale_phen)
for mode in truth flare
do
  calls="$out/example/truth.tsv"
  if [ "$mode" = flare ]; then calls="$base/results/lai/workbench_calls.tsv.gz"; fi
  "${transmission[@]}" score "${rel[@]}" --vcf "$p/phased.vcf" \
    --map "$p/map.tsv" --calls "$calls" --sources A B --out "$out/$mode"
  "${transmission[@]}" fit "${trait[@]}" --scores "$out/$mode/scores.tsv" --axes A --baseline B \
    --out "$out/$mode/estimates.json"
done
"$py" "$base/run.py" validate --example "$out/example" --calls "$calls" --out "$out/phase.json"
for pc in PC1 PC3
do
  "${transmission[@]}" pc "${rel[@]}" "${trait[@]}" --vcf "$p/phased.vcf" \
    --loadings "$base/examples/pc/loadings.tsv" --pc "$pc" --orientation "$out/truth/orientation.tsv" \
    --ancestry "$out/truth/scores.tsv" --source A --parent-phenotypes "$base/examples/pc/parent_phenotypes.tsv" \
    --out "$out/$pc"
done
printf 'Estimates and diagnostics in %s/{truth,flare,PC1,PC3}\n' "$out"
