# Use the same Python environment for the example code and pgs.py.
py=${PYTHON:-python}
command -v "$py" >/dev/null
if [[ -n "${SNIPAR_PGS:-}" ]]; then
    command -v "$SNIPAR_PGS" >/dev/null
    transmission=("$SNIPAR_PGS" --transmission)
else
    transmission=("$py" -m snipar.scripts.pgs --transmission)
fi
