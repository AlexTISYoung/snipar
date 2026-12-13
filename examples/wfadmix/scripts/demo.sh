#!/usr/bin/env bash
# Entirely synthetic demo. Run from the repository root.
set -eu
out=${1:-runs}
snipar-admix workbench demo --out "$out/example"
p="$out/example/prepared"
for mode in truth flare
do
  calls="$out/example/truth.tsv"
  if [ "$mode" = flare ]; then calls=results/lai/workbench_calls.tsv.gz; fi
  snipar-admix score --families "$p/families.tsv" --vcf "$p/phased.vcf" \
    --map "$p/map.tsv" --calls "$calls" --sources A B --out "$out/$mode"
  snipar-admix fit --scores "$out/$mode/scores.tsv" --axes A --baseline B \
    --out "$out/$mode/estimates.json"
done
snipar-admix validate --example "$out/example" --calls "$calls" --out "$out/phase.json"
for pc in PC1 PC3
do
  snipar-admix pc --families "$p/families.tsv" --vcf "$p/phased.vcf" \
    --loadings examples/pc/loadings.tsv --pc "$pc" --orientation "$out/truth/orientation.tsv" \
    --ancestry "$out/truth/scores.tsv" --source A --parent-phenotypes examples/pc/parent_phenotypes.tsv \
    --out "$out/$pc"
done
printf 'Estimates and diagnostics in %s/{truth,flare,PC1,PC3}\n' "$out"
