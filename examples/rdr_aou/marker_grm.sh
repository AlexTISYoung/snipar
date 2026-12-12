#!/usr/bin/env bash
# WGS, array and fitted genomic covariance models need a separate diploid GRM.
# The ordinary joint12 fit reads the smaller sibling contrasts from the design.
set -euo pipefail
[[ $# == 2 ]] || { echo "Usage: $0 RUN CUTOFF_DIR" >&2; exit 2; }
run=$1; fit=$2
[[ -s "$fit/diploid.npz" ]] && exit 0
joined="$run/joined"
segments="$joined/segments.tsv.gz"
if [[ -s "$fit/segments.tsv.gz" ]]; then
  segments="$fit/segments.tsv.gz"
elif [[ "$run" != "$fit" && (! -s "$fit/cutoff_cm" || $(cat "$fit/cutoff_cm") != 2) ]]; then
  echo "Missing cutoff-specific segments in $fit. Rebuild with rerun_cutoff.sh or provide the matched diploid.npz." >&2
  exit 1
fi
"${SNIPAR_RDR:-snipar-rdr}" reml-grm --genotyped "$run/genotyped.tsv" --segments "$segments" \
  --mask "$joined/mask.tsv" --hbd "$joined/hbd.tsv.gz" --sibling-design "$fit/design.sqlite" \
  --grm-buffer-mib "${GRM_BUFFER_MIB:-256}" --tmpdir "${GRM_TMPDIR:-$fit}" --out "$fit/diploid.npz"
