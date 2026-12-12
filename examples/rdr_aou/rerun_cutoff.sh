#!/usr/bin/env bash
# Usage: bash rerun_cutoff.sh RUN_2CM {4|3|2} NEW_DIRECTORY PHENOTYPES TRAIT [COVARIATE ...]
set -euo pipefail
[[ $# -ge 5 && "$2" =~ ^[234]$ ]] || { echo "Expected run, cutoff, new output, phenotype file, trait and optional covariates" >&2; exit 2; }
run=$1; cm=$2; out=$3; phen=$4; trait=$5; shift 5
mkdir "$out"
printf '%s\n' "$cm" > "$out/cutoff_cm"
joined="$run/joined"
segments="$joined/segments.tsv.gz"
if [[ "$cm" != 2 ]]; then
  # Shared nuclear-family membership includes co-parents and people with multiple roles.
  python - "$run/families.tsv" > "$out/within.tsv" <<'PY'
import csv, itertools, sys
from collections import defaultdict
families = defaultdict(set)
with open(sys.argv[1]) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        families[r["family_id"]].update(r[k] for k in ("child_id","mother_id","father_id")
                                        if r[k] not in ("", "0", ".", "NA", "N/A", "nan", "-9"))
for members in families.values():
    for a,b in itertools.combinations(sorted(members), 2):
        print(a,b,sep="\t")
PY
  gzip -dc "$segments" | LC_ALL=C awk -F '\t' -v t="$cm" -v pairs="$out/within.tsv" '
    BEGIN {while ((getline < pairs)>0) {w[$1,$2]=1; w[$2,$1]=1}; close(pairs)}
    NR==1 {if ($1!="id1" || $3!="id2" || $6!="start_cm" || $7!="end_cm") exit 2; print; next}
    $1==$3 || (($1,$3) in w) || $7-$6+1e-9>=t' | gzip -1 > "$out/segments.partial"
  mv "$out/segments.partial" "$out/segments.tsv.gz"
  segments="$out/segments.tsv.gz"
fi
rdr=${SNIPAR_RDR:-snipar-rdr}
shared=(--segments "$segments" --genotyped "$run/genotyped.tsv" --mask "$joined/mask.tsv" --hbd "$joined/hbd.tsv.gz")
pair_flags=()
case "${PACK_PAIRS:-auto}" in
  1) pair_flags+=(--pack-pairs) ;;
  0) pair_flags+=(--no-pack-pairs) ;;
  auto) ;;
  *) echo "PACK_PAIRS must be auto, 0 or 1" >&2; exit 2 ;;
esac
"$rdr" design ${pair_flags[@]+"${pair_flags[@]}"} "${shared[@]}" --pedigree "$run/families.tsv" --origins "$joined/origins.tsv" \
  --sibling-states "$joined/sibling_states.tsv.gz" --out "$out/design.sqlite"
if [[ "${BUILD_MARKER_GRM:-0}" == 1 ]]; then bash "$(dirname "$0")/marker_grm.sh" "$run" "$out"; fi
options=(--contrast-solver "${CONTRAST_SOLVER:-auto}")
if [[ -n "${POPULATION_PREVALENCE:-}" ]]; then options+=(--population-prevalence "$POPULATION_PREVALENCE"); fi
if [[ -n "${POPULATION_PREVALENCES:-}" ]]; then options+=(--population-prevalences "$POPULATION_PREVALENCES"); fi
if [[ "${NO_LIABILITY:-0}" == 1 ]]; then options+=(--no-liability); fi
"$rdr" joint12 "${options[@]}" --design "$out/design.sqlite" --phenotypes "$phen" \
  --trait "$trait" --covariates "$@" --interval-se working --jackknife-groups 0 --out "$out/height"
