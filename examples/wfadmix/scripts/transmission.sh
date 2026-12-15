# Use the same Python environment for the example code and pgs.py.
py=${PYTHON:-python}
command -v "$py" >/dev/null
if [[ -n "${SNIPAR_PGS:-}" ]]; then
    command -v "$SNIPAR_PGS" >/dev/null
    pgs=("$SNIPAR_PGS")
else
    pgs=("$py" -m snipar.scripts.pgs)
fi
transmission=("${pgs[@]}" --transmission)
