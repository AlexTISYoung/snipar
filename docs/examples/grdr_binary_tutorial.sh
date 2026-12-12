#!/usr/bin/env bash
# Start in the output directory from grdr_snp_ibd_tutorial.sh.
set -euo pipefail
umask 077

for f in phenotypes.tsv pedigree.tsv genotyped.tsv design.sqlite array_matrices/manifest.json; do
    [[ -s "$f" ]] || { echo "Run the array and IBD tutorial first. Missing $f" >&2; exit 2; }
done
out=${1:-binary_demo}
mkdir -m 700 -- "$out"

# 1. Generate two illustrative indicators from the simulated outcomes.
python - "$out" <<'PY'
import csv
from pathlib import Path
import sys
import numpy as np

out = Path(sys.argv[1])
rng = np.random.default_rng(92403)
with open("phenotypes.tsv") as source, (out/"traits.tsv").open("w") as target:
    w = csv.writer(target, delimiter="\t", lineterminator="\n")
    w.writerow(["id","age","pc1","y","a","b"])
    for r in csv.DictReader(source, delimiter="\t"):
        pc, u, v = rng.normal(size=3)
        y = float(r["y"])
        w.writerow([r["id"],r["age"],pc,y,int(y + u + .4*pc > .8),int(.6*y + v > .7)])
PY

# 2. Screen each trait and each intersection, then predict risks in held-out families.
raw=(--pedigree pedigree.tsv --genotyped genotyped.tsv --phenotypes "$out/traits.tsv")
snipar-rdr screen "${raw[@]}" --covariates age pc1 --min-n 100 --min-cases 30 --out "$out/screen"
snipar-rdr standardize "${raw[@]}" --screen "$out/screen" --pcs pc1 --out "$out/adjusted"
ph="$out/adjusted/phenotypes.tsv"

# 3. Use the sample fraction and an illustrative external prevalence, in turn.
ibd=(joint12 --design design.sqlite --phenotypes "$ph" --trait a --jackknife-groups 0)
snipar-rdr "${ibd[@]}" --out "$out/sample"
snipar-rdr "${ibd[@]}" --population-prevalence 0.12 --out "$out/supplied"

# 4. Read prevalences by column name. These values only illustrate the options.
printf 'trait\tprevalence\nb\t0.18\na\t0.12\n' > "$out/prevalences.tsv"
markers=(--matrices array_matrices --phenotypes "$ph" --population-prevalences "$out/prevalences.tsv" --between-only)
snipar-rdr snp-fit "${markers[@]}" --trait a --fitted-component-se --out "$out/array"
snipar-rdr snp-rg "${markers[@]}" --pairs "$out/screen/pairs.tsv" --out "$out/pairs"

# 5. Check both scales, the names in the prevalence file and the three trait pairs.
python - "$out" <<'PY'
import csv
from pathlib import Path
import sys

out = Path(sys.argv[1])
def rows(path):
    with (out/path).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))

a,b = [next(r for r in rows(prefix+".estimates.tsv") if r["method"]=="joint12")
       for prefix in ["sample","supplied"]]
assert a["h2"] == b["h2"] and a["working_se"] == b["working_se"]
assert a["prevalence_source"] == "sample" and b["prevalence_source"] == "supplied"
assert a["liability_h2"] and b["liability_h2"] and a["liability_h2"] != b["liability_h2"]
for r in [a,b]:
    print(r["prevalence_source"],"observed",r["h2"],"liability",r["liability_h2"],"SE",r["liability_se"])
assert {float(r["population_prevalence"]) for r in rows("array.fitted_components.tsv")} == {.12}
pairs = rows("pairs/correlations.tsv")
assert len(pairs)==3
for row in pairs:
    for k in ("1","2"):
        trait = row["trait"+k]
        if trait != "y":
            assert float(row["population_prevalence"+k]) == {"a":.12, "b":.18}[trait]
    assert abs(float(row["c12"])-float(row["liability_c12"]))>1e-10
PY
