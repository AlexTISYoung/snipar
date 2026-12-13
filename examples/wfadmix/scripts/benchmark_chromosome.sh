#!/usr/bin/env bash
# Compare one external caller on an existing private chromosome simulation.
set -euo pipefail
umask 077
if [[ $# != 3 ]]; then
    echo "Usage: benchmark_chromosome.sh RUN flare|inferred-flare|rfmix clean|switch" >&2
    exit 2
fi
d=$1
method=$2
cond=$3
case "$cond" in clean|switch) ;; *) echo "Choose clean or switch" >&2; exit 2 ;; esac
case "$method" in
    flare|inferred-flare) : "${FLARE_JAR:?Supply the FLARE jar}" ;;
    rfmix) ;;
    *) echo "Choose flare, inferred-flare or rfmix" >&2; exit 2 ;;
esac
scripts=$(cd "$(dirname "$0")" && pwd)
py=${PYTHON:-python}
if [[ -d "$scripts/../wfadmix" ]]; then
    export PYTHONPATH="$scripts/..${PYTHONPATH:+:$PYTHONPATH}"
    admix=("$py" -m wfadmix)
else
    admix=(snipar-admix)
fi
if [[ -n "${SNIPAR_ADMIX:-}" ]]; then admix=("$SNIPAR_ADMIX"); fi
command -v "$py" >/dev/null
command -v "${admix[0]}" >/dev/null
folder="$d/$cond/$method"
out="$folder/caller"
if [[ ! -s "$d/$cond/phase/phased.vcf" ]]; then
    echo "Complete chromosome phasing first." >&2
    exit 2
fi
# Avoid overwriting score reports from a previous run with separate caller files.
mkdir "$folder"
"$py" "$scripts/compare_callers.py" --root "$d" --condition "$cond" --method "$method" --out "$out"
sources=(A B C)
if [[ "$method" == rfmix ]]; then
    "$py" "$scripts/convert_windows.py" --root "$d" --directory "$out" > "$out/windows.json"
else
    "${admix[@]}" lai convert --input "$out/chr22.anc.vcf.gz" --phased "$d/$cond/phase/phased.vcf" \
        --out "$out/calls.tsv.gz"
    if [[ "$method" == inferred-flare ]]; then
        read -r -a sources < "$out/sources_for_audit.txt"
    fi
fi
"${admix[@]}" chromosome audit --out "$d" --condition "$cond" --label "$method" \
    --calls "$out/calls.tsv.gz" --sources "${sources[@]}"
