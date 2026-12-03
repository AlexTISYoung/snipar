#!/usr/bin/env bash
# Run from the study directory shown in the family LD biobank walkthrough.
set -eu
action=${1:?Usage: family_ld_biobank.sh score|fit CHROMOSOME ...}
shift
if (( $# == 0 )); then echo "Supply the chromosomes to score or fit." >&2; exit 2; fi
mode=${REFERENCE_MODE:-split}
out="analysis/$mode"
scratch=${FAMILY_LD_SCRATCH:-scratch}
threads=${THREADS:-2}
export OPENBLAS_NUM_THREADS="$threads" MKL_NUM_THREADS="$threads" OMP_NUM_THREADS="$threads" VECLIB_MAXIMUM_THREADS="$threads"
mkdir -p "$out" "$scratch"
TMPDIR=$(cd "$scratch" && pwd)
export TMPDIR
case "$action" in
score)
    reference_args=(--pedigree families/pedigree.txt)
    if [[ -n "${KING_FILE:-}" ]]; then
        reference_args=(--king "$KING_FILE" --agesex "${AGESEX_FILE:?Set AGESEX_FILE with KING_FILE}")
    fi
    if [[ -n "${GRM_SEG:-}" ]]; then
        reference_args+=(--grm "$GRM_SEG" --sparse_thresh "${GRM_THRESHOLD:-0.05}")
    fi
    if [[ -n "${SHARED_SCALES:-}" ]]; then
        reference_args+=(--scale-file "$SHARED_SCALES" --save-projections)
    fi
    for chr in "$@"; do
        source_bgen="genotypes/chr$chr.bgen"
        cache="$out/chr$chr.npz"
        { time -p family_ld.py score --bgen "$source_bgen" --chr_range "$chr" \
            "${reference_args[@]}" --keep families/probands.txt \
            --reference-mode "$mode" --threads "$threads" --probes "${PROBES:-256}" --seed "${PROBE_SEED:-1}" \
            --probe-block "${PROBE_BLOCK:-32}" --tmpdir "$TMPDIR" --out "$cache"; } \
            > "$out/chr$chr.log" 2>&1 || { cat "$out/chr$chr.log" >&2; exit 1; }
        python - "$source_bgen" "$cache" <<'PY' >> "$out/chr$chr.log"
import platform
import sys
from importlib.metadata import version

import numpy as np
from snipar.utilities import open_bgen

with open_bgen(sys.argv[1]) as source, np.load(sys.argv[2]) as cache:
    print("snipar", version("snipar"), "platform", platform.platform())
    print("input BGEN records", source.nvariants, "genotyped people", len(source.samples))
    for key in ("n_causal", "n_rows", "trio", "sibling", "phased_duo", "reference_mode", "probes", "seed"):
        print(key, cache[key].item())
    if cache["reference_mode"].item() == "split":
        print("reference rows per half", cache["n_half_a"].item(), cache["n_half_b"].item())
PY
        cat "$out/chr$chr.log"
    done
    ;;
fit)
    : "${HEIGHT_VARIANCE:?Set HEIGHT_VARIANCE in the GWAS trait units squared}"
    : "${BMI_VARIANCE:?Set BMI_VARIANCE in the GWAS trait units squared}"
    caches=(); height=(); bmi=()
    for chr in "$@"; do
        caches+=("$out/chr$chr.npz")
        height+=("stats/height/chr$chr.sumstats.hdf5")
        bmi+=("stats/bmi/chr$chr.sumstats.hdf5")
    done
    family_ld.py h2 --cache "${caches[@]}" --sumstats "${height[@]}" \
        --phenotype-variances "$HEIGHT_VARIANCE" --out "$out/height.h2.json"
    family_ld.py h2 --cache "${caches[@]}" --sumstats "${bmi[@]}" \
        --phenotype-variances "$BMI_VARIANCE" --out "$out/bmi.h2.json"
    family_ld.py rg --cache "${caches[@]}" --trait1 "${height[@]}" --trait2 "${bmi[@]}" \
        --phenotype-variances "$HEIGHT_VARIANCE" "$BMI_VARIANCE" --out "$out/height-bmi.rg.json"
    ;;
*) echo "Use score or fit." >&2; exit 2 ;;
esac
