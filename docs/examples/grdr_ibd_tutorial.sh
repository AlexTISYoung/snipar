#!/usr/bin/env bash
# Run the IBD example from an environment with SNIPar installed.
# Run with bash grdr_ibd_tutorial.sh
set -euo pipefail
umask 077

WORKDIR="${1:-grdr_ibd_demo}"
# Create a fresh, private directory. An existing path could hold study data.
if ! mkdir -m 700 -- "$WORKDIR"; then
    printf 'Choose a new directory under an existing parent. No files written in %s.\n' "$WORKDIR" >&2
    exit 1
fi
cd -- "$WORKDIR"

command -v snipar-rdr >/dev/null || { echo "Install SNIPar first" >&2; exit 1; }

# 1. Simulate a mixed-family pedigree (0-, 1-, and 2-parent nuclear homes,
#    including an unphenotyped sibling in selected families) with exact phased
#    founder IBD tracts, no within-person HBD, and partial origin support.
python - <<'PY'
import csv, itertools
from pathlib import Path
import numpy as np

rng = np.random.default_rng(202619)
blocks = 12
n_clans = 36
founder_effects = rng.normal(0.0, 1.0, size=(n_clans, blocks, 16))

ped, geno, origin, phen, seg = [], [], [], [], []
for clan in range(n_clans):
    genos = {}
    # Mix of 0-parent sibships, 1-parent duos, 2-parent trios, 1-parent sibships, and 2-parent sibships
    designs = ((2, 0), (1, 1), (1, 2), (2, 1), (2, 2), (3, 0))
    clan_env = rng.normal(0.0, 0.45)  # shared environment within a pedigree
    for f, (n_kids, n_typed_par) in enumerate(designs):
        fam = f"c{clan}f{f}"
        parents = [fam + "m", fam + "p"]
        kids = [f"{fam}k{i}" for i in range(n_kids)]
        first = np.stack([rng.integers(2, size=blocks), rng.integers(2, size=blocks) + 2])
        second = np.stack([np.repeat(4 + 2 * f, blocks), np.repeat(5 + 2 * f, blocks)])
        adults = [first, second]
        known = [] if n_typed_par == 0 else ([clan % 2] if n_typed_par == 1 else [0, 1])
        for k in known:
            geno.append(parents[k])
        for k in (0, 1):
            genos[parents[k]] = adults[k]

        # Parental genetic nurture + shared household environment
        mid_g = sum(founder_effects[clan, np.arange(blocks), adults[s][h]].sum()
                    for s in (0, 1) for h in (0, 1)) / 2.0
        fam_env = clan_env + 0.30 * mid_g / np.sqrt(blocks)
        age = rng.normal(0.0, 1.0, size=n_kids)
        for j, kid in enumerate(kids):
            geno.append(kid)
            ped.append([fam, kid, parents[0], parents[1], f"block_{clan}"])
            t = np.stack([a[rng.integers(2, size=blocks), np.arange(blocks)] for a in adults])
            direct_g = (founder_effects[clan, np.arange(blocks), t[0]].sum() +
                        founder_effects[clan, np.arange(blocks), t[1]].sum()) / np.sqrt(2.0 * blocks)
            y_val = 0.25 * age[j] + np.sqrt(0.45) * direct_g + fam_env + rng.normal(0.0, np.sqrt(0.45))
            # Leave the 3rd child of 3-child families unphenotyped to illustrate reference sharpening
            phen.append([kid, "." if j == 2 else f"{y_val:.6f}", f"{age[j]:.6f}"])
            switch = rng.integers(2, size=blocks)
            genos[kid] = np.take_along_axis(t, np.stack([switch, 1 - switch]), axis=0)
            if n_typed_par == 1:
                # Provide supported parental origin on all but the last interval (partial origin policy)
                for b in range(blocks - 1):
                    origin.append([kid, parents[known[0]], "1", b * 10, (b + 1) * 10, int(switch[b] != known[0])])
    for (i, u), (j, v) in itertools.combinations(genos.items(), 2):
        for a, b in itertools.product(range(2), repeat=2):
            for k in np.flatnonzero(u[a] == v[b]):
                seg.append([i, a, j, b, "1", k * 10, (k + 1) * 10])

def write_tsv(name, header, rows):
    with Path(name).open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)

write_tsv("pedigree.tsv", "family_id child_id mother_id father_id block_id", ped)
family_ids = sorted({row[0] for row in ped})
write_tsv("families.tsv", "family_id exposure", [(f,rng.normal()) for f in family_ids])
write_tsv("genotyped.tsv", "id", ((g,) for g in geno))
write_tsv("phenotypes.tsv", "id trait_y age", phen)
write_tsv("segments.tsv", "id1 hap1 id2 hap2 chrom start_cm end_cm", seg)
write_tsv("origins.tsv", "child_id parent_id chrom start_cm end_cm hap", origin)
write_tsv("hbd.tsv", "id chrom start_cm end_cm", [])
write_tsv("mask.tsv", "chrom start_cm end_cm", [["1", 0, blocks * 10]])
PY

# 2. Screen candidate outcomes and inspect study family counts
snipar-rdr screen --pedigree pedigree.tsv --genotyped genotyped.tsv \
  --phenotypes phenotypes.tsv --covariates age --min-n 100 --out screen_out

snipar-rdr plan --pedigree pedigree.tsv --genotyped genotyped.tsv \
  --phenotypes phenotypes.tsv --traits trait_y --covariates age --mask mask.tsv --origins origins.tsv --out plan.json

# 3. Build the IBD design with HBD and partial origins
snipar-rdr design --pedigree pedigree.tsv --genotyped genotyped.tsv \
  --segments segments.tsv --hbd hbd.tsv --origins origins.tsv \
  --origin-policy partial --mask mask.tsv --out design.sqlite

# 4. Run phenotype-free Mendelian balance check on complete trios
snipar-rdr balance --design design.sqlite --out balance.tsv

# 5. Fit the pooled estimate and its working standard error
snipar-rdr joint12 --design design.sqlite --phenotypes phenotypes.tsv \
  --pheno trait_y --covariates age --out ibd_fit

# 6. Prepare a summary for review under local disclosure rules
snipar-rdr report --scope pilot --cohort DEMO --analysis ibd-v1 \
  --pheno trait_y --plan plan.json --ibd ibd_fit --out review_summary.json

python - <<'PY'
import csv, json
from pathlib import Path

with Path("ibd_fit.estimates.tsv").open() as fh:
    rows = {r["method"]: r for r in csv.DictReader(fh, delimiter="\t")}
qc = json.loads(Path("ibd_fit.qc.json").read_text())
j12 = rows["joint12"]
print(f"Primary IBD GRDR (joint12): h2 = {float(j12['h2']):.3f} "
      f"(working SE = {float(j12['working_se']):.3f})")
print("Pooling method", qc["joint12_estimator"], "with", qc["joint12_component_count"], "components")
decision = qc["working_component_diagnostics"]["pair_evaluation"]["contrast_solver"]
print("Sibling contrast solver:", decision["used"], decision["reason"])
print("Active component weights:", {k: round(v, 3) for k, v in qc["weights"]["joint12"].items()})
PY

# 7. Replay the paired comparison, then test a measured family exposure.
snipar-rdr sharing-test --ibd ibd_fit --out replay
# Reproduce the comparison without the extra equation from the same fit.
snipar-rdr sharing-test --ibd ibd_fit --no-sibling-differences --out original
snipar-rdr axc --design design.sqlite --phenotypes phenotypes.tsv \
  --pheno trait_y --covariates age --moderators families.tsv \
  --moderator exposure --out exposed

python - <<'PY'
import csv, json, math

with open("ibd_fit.sharing.tsv") as f:
    r = next(csv.DictReader(f, delimiter="\t"))
with open("replay.sharing.tsv") as f:
    assert r == next(csv.DictReader(f, delimiter="\t"))
with open("original.sharing.tsv") as f:
    original = next(csv.DictReader(f, delimiter="\t"))
assert r["model"] == "sibship_measured_siblings"
assert math.isclose(float(original["within_h2"]), float(r["within_h2"]))
assert math.isclose(float(original["difference"]), float(r["original_difference"]))
assert math.isclose(float(r["difference_change"]),
                    float(original["between_h2"]) - float(r["between_h2"]), abs_tol=1.e-9)
v = float(r["within_se"])**2 + float(r["between_se"])**2 - 2*float(r["sampling_covariance"])
assert math.isclose(v, float(r["working_se"])**2, rel_tol=1e-9)
with open("review_summary.json") as f:
    assert math.isclose(float(r["difference"]), json.load(f)["ibd"]["sharing"]["difference"])
print("Comparison and paired SE verified. The randomly drawn exposure is a null example.")
PY

# 8. A separate illustration using two independent, invented studies.
# The one-chromosome pilot above is ineligible for a genome-wide meta-analysis.
printf 'cohort\tanalysis\tscale\twithin_h2\twithin_se\tbetween_h2\tbetween_se\tsampling_covariance\tcommon_h2\tcommon_se\n' > independent.tsv
printf 'X\ttest-v1\tobserved\t0.30\t0.20\t0.10\t0.10\t0.01\t0.20\t0.10\n' >> independent.tsv
printf 'Y\ttest-v1\tobserved\t0.90\t0.10\t0.70\t0.20\t-0.01\t0.80\t0.10\n' >> independent.tsv
snipar-rdr ibd-meta --estimates independent.tsv --out check
python - <<'PY'
import csv, json, math
with open("check.ibd_meta_matched.tsv") as f:
    r, = csv.DictReader(f, delimiter="\t")
    for key, expected in [("within_h2", .48), ("between_h2", .28), ("difference", .2)]:
        assert math.isclose(float(r[key]), expected)
with open("check.ibd_meta.json") as f:
    x = json.load(f)["analysis"]["test-v1"]["estimates"]
for k, ans in dict(common=.5, within=.78, between=.22, paired_difference=.2).items():
    assert math.isclose(x[k]["estimate"], ans, rel_tol=1e-9)
    print(f"{k}: {x[k]['estimate']:.3f}")
PY
