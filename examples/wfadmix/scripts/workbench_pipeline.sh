#!/usr/bin/env bash
# In the Workbench use an approved private filesystem for all outputs and logs.
set -euo pipefail
umask 077
usage() {
    cat >&2 <<'EOF'
Usage: workbench_pipeline.sh demo NEW_OUT
       workbench_pipeline.sh run INPUT NEW_OUT [RELATIONSHIPS] [OUTCOME]
       workbench_pipeline.sh v9 MOUNTED_V9 MAP_ZIP NEW_OUT [OUTCOME]
RELATIONSHIPS: (--pedigree FILE [--pedigree_nan CODE] | --king FILE --agesex FILE) [--keep FILE]
OUTCOME: [--phenofile FILE] [--pheno NAME | --phen_index N] [--missing_char CODE] [--covar FILE] [--scale_phen]
Native relationships require --phenofile. Without them, run uses screened samples.tsv and pairs.tsv.
v9 always selects the original measured height sample. Overrides affect fit only.
EOF
    exit 2
}
[[ $# -ge 2 ]] || usage
mode=$1
scripts="$(cd "$(dirname "$0")" && pwd)"
method=${LAI:-learn}
[[ "$method" == learn || "$method" == flare ]] || usage
case "$mode" in
    demo) [[ $# == 2 ]] || usage; out=$2; input="$out/input"; shift 2 ;;
    run) [[ $# -ge 3 ]] || usage; input=$2; out=$3; shift 3 ;;
    v9) [[ $# -ge 4 ]] || usage; release=$2; archive=$3; out=$4; input="$out/input"; shift 4 ;;
    *) usage ;;
esac
relationships=()
outcome=()
external_phen=0
external_cov=0
while (( $# )); do
    case "$1" in
        --pedigree|--pedigree_nan|--king|--agesex|--keep)
            [[ "$mode" == run && $# -ge 2 ]] || usage
            relationships+=("$1" "$2")
            shift 2 ;;
        --phenofile|--pheno|--phen|--phen_index|--missing_char|--covar)
            [[ $# -ge 2 ]] || usage
            if [[ "$1" == --phenofile ]]; then external_phen=1; fi
            if [[ "$1" == --covar ]]; then external_cov=1; fi
            outcome+=("$1" "$2")
            shift 2 ;;
        --scale_phen) outcome+=("$1"); shift ;;
        *) usage ;;
    esac
done
if (( ${#relationships[@]} && !external_phen )); then
    echo "Supply --phenofile for the native pedigree or KING roster." >&2
    exit 2
fi
if [[ "$mode" == v9 ]] && (( external_phen )); then
    echo "v9 retains the original measured height sample. Only the fitted phenotype changes." >&2
fi
if [[ -n "${COVARIATES:-}" ]] && (( external_cov )); then
    echo "Choose --covar or COVARIATES." >&2
    exit 2
fi
[[ ! -e "$out" ]] || { echo "Choose a fresh run directory" >&2; exit 2; }
source "$scripts/transmission.sh"
if [[ "$method" == flare ]]; then
    : "${FLARE_JAR:?Supply the FLARE jar}" "${FLARE_MODEL:?Supply a fixed trained model}"
    command -v "${JAVA:-java}" >/dev/null
fi
mkdir -p "$(dirname "$out")"
mkdir "$out"
stage=inputs
trap 'echo "Failed during $stage. Inspect $out and rerun in a fresh directory." >&2' ERR
if [[ "$mode" == demo ]]; then
    "$py" "$scripts/../run.py" workbench pipeline demo --out "$input"
elif [[ "$mode" == v9 ]]; then
    rdr=${RDR_AOU:-"$scripts/../../rdr_aou"}
    opt=()
    if [[ -n "${PILOT_MAX_PEOPLE:-}" ]]; then
        opt+=(--pilot-max-people "$PILOT_MAX_PEOPLE" --pilot-seed "${PILOT_SEED:-20261203}")
    fi
    if [[ -n "${OMOP_ROWS:-}" ]]; then opt+=(--omop-rows "$OMOP_ROWS"); fi
    "$py" "$rdr/v9_height.py" --release "$release" --map-zip "$archive" --out "$out/v9" \
        --pcs "${N_PCS:-10}" ${opt[@]+"${opt[@]}"}
    stage=extract
    "$py" "$scripts/workbench_v9.py" --release "$release" --rdr "$rdr" --run "$out" \
        --train-people "${TRAIN_PEOPLE:-192}" --seed "${TRAIN_SEED:-625}" \
        --min-bp "${MIN_BP:-50000}" --method "$method"
    if (( !external_cov )); then COVARIATES=${COVARIATES:-"age male"}; fi
    ALLOW_DOT=${ALLOW_DOT:-1}
fi
dot=()
case "${ALLOW_DOT:-0}" in
    1) dot+=(--allow-dot) ;;
    0) ;;
    *) usage ;;
esac
stage=plan
"${transmission[@]}" workbench pipeline plan --input "$input" --out "$out" --method "$method" \
    --people "${BATCH_PEOPLE:-64}" ${dot[@]+"${dot[@]}"} ${relationships[@]+"${relationships[@]}"}
if [[ "$mode" == v9 ]]; then
    stage="first-degree ancestry composition"
    ancestry="$release/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv"
    has_label=$("$py" -c 'import csv,sys
with open(sys.argv[1]) as f:
    print(int("ancestry_pred_other" in next(csv.reader(f, delimiter="\t"))))' "$ancestry")
    if [[ "$has_label" == 1 ]]; then
        report=("$py" "$scripts/ancestry_composition.py" --ancestry "$ancestry"
                --pairs "$out/king/relationships.kin0")
        "${report[@]}" --out "$out/first_degree.json"
        "${report[@]}" --families "$out/roster/families.tsv" --out "$out/retained_first_degree.json"
    else
        echo "Ancestry composition unavailable. ancestry_preds.tsv lacks ancestry_pred_other." \
            > "$out/ancestry_composition_unavailable.txt"
        cat "$out/ancestry_composition_unavailable.txt" >&2
    fi
fi
grid="$out/grid"
stage=training
if [[ "$method" == learn ]]; then
    read -r -a candidates <<< "${K_GRID:-1 2 3 4}"
    model_opts=(--generations "${GENERATIONS:-10}" --single-prior "${SINGLE_PRIOR:-.2}"
                --shrink "${SHRINK:-.25}" --batch "${DECODE_PEOPLE:-16}")
    "${transmission[@]}" learn fit --vcf "$grid/phased.vcf" --map "$grid/map.tsv" \
        --unrelated "$grid/unrelated.txt" --k "${candidates[@]}" --seed "${FIT_SEED:-625}" \
        --starts "${STARTS:-3}" --iterations "${ITERATIONS:-25}" "${model_opts[@]}" --out "$out/model"
    "$py" -c 'import json,sys;print(*json.load(open(sys.argv[1]))["sources"])' \
        "$out/model/diagnostics.json" > "$out/sources.txt"
else
    # The user supplies model source names in the desired contrast order.
    printf '%s\n' "${SOURCES:?Supply the FLARE source names separated by spaces}" > "$out/sources.txt"
fi
read -r -a labels < "$out/sources.txt"
if (( ${#labels[@]} < 2 )); then
    echo "The fitted model supports one source. No within-family source contrast is identifiable." >&2
    printf '%s\n' 'one source' > "$out/NO_CONTRAST"
    exit 0
fi
baseline=${BASELINE:-${labels[${#labels[@]}-1]}}
axes=()
for label in "${labels[@]}"; do
    if [[ "$label" != "$baseline" ]]; then axes+=("$label"); fi
done
if (( ${#axes[@]} + 1 != ${#labels[@]} )); then
    echo "The omitted source must occur exactly once" >&2
    exit 2
fi
for batch in "$out"/batches/*; do
    echo "Processing family batch ${batch##*/}"
    stage="QC in ${batch##*/}"
    "${transmission[@]}" workbench pipeline prepare --out "$out" --batch "$batch" \
        --minimum "${MIN_GRID:-0.90}" --max-error "${MAX_ERROR:-0.005}" ${dot[@]+"${dot[@]}"}
    stage="pedigree phasing in ${batch##*/}"
    map="$batch/qc/map.tsv"
    phase="$batch/phase"
    common=(--families "$batch/families.tsv" --map "$map" --min-posterior "${MIN_ORIGIN:-.9}")
    joint=()
    if [[ -n "${JOINT:-}" ]]; then joint+=(--joint "$JOINT"); fi
    "${transmission[@]}" phase "${common[@]}" --vcf "$batch/qc/phased.vcf" \
        --switch-rate "${SWITCH_RATE:-.05}" ${joint[@]+"${joint[@]}"} --out "$phase"
    stage="ancestry inference in ${batch##*/}"
    calls="$batch/calls.tsv.gz"
    if [[ "$method" == learn ]]; then
        "${transmission[@]}" learn project --model "$out/model/model.npz" --allow-subset \
            --map "$map" --vcf "$phase/phased.vcf" "${model_opts[@]}" --out "$calls"
    else
        awk 'NR>1 {print $1, ".", $3, $2}' "$map" > "$batch/analysis.map"
        "${JAVA:-java}" "-Xmx${JAVA_HEAP:-4g}" -jar "$FLARE_JAR" "gt=$phase/phased.vcf" \
            "ref=$grid/phased.vcf" "ref-panel=$input/reference.tsv" "map=$batch/analysis.map" \
            "model=$FLARE_MODEL" em=false min-mac=0 min-maf=0 probs=true seed=2418 \
            "nthreads=${THREADS:-1}" "out=$batch/flare"
        "${transmission[@]}" lai convert --input "$batch/flare.anc.vcf.gz" --phased "$phase/phased.vcf" --out "$calls"
    fi
    stage="scoring in ${batch##*/}"
    "${transmission[@]}" score "${common[@]}" --vcf "$phase/phased.vcf" --phase-dir "$phase" \
        --sources "${labels[@]}" --calls "$calls" --min-confidence "${MIN_CONFIDENCE:-0}" \
        --weighting "${WEIGHTING:-bp}" --min-coverage "${MIN_COVERAGE:-.95}" --out "$batch/score"
done
stage=join
"${transmission[@]}" workbench pipeline join --out "$out" --sources "${labels[@]}"
stage=fit
fit=(--scores "$out/scores.tsv" --axes "${axes[@]}" --baseline "$baseline" ${outcome[@]+"${outcome[@]}"})
if [[ -n "${COVARIATES:-}" ]]; then
    read -r -a cov <<< "$COVARIATES"
    fit+=(--covariates "${cov[@]}")
fi
"${transmission[@]}" fit "${fit[@]}" --out "$out/estimates.json"
if [[ -n "${GRM:-}" ]]; then
    stage="sparse GRM fit"
    "${transmission[@]}" grm "${fit[@]}" --grm "$GRM" --sparse-thresh "${SPARSE_THRESH:-.05}" --out "$out/grm.json"
fi
if [[ "$mode" == demo ]]; then
    stage="synthetic truth check"
    "$py" "$scripts/../run.py" workbench pipeline audit-demo --out "$out"
fi
printf '%s\n' "$method" > "$out/COMPLETE"
echo "Complete. Inspect diagnostics.json and estimates.json in $out"
