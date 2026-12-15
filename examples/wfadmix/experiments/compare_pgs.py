"""Compare reference-centred PC projections with observed-only PGS scoring."""
import csv
import json
import math
import subprocess
import sys
from pathlib import Path

from snipar.wfadmix.pc import _compare, table

SNIPAR_SHA = "e2afa3c65e486503a97da92f01e18a90862a8e43"


def compare(projection, vcf, mapfile, out, checkout=None):
    """Compare against this installation's phased robust PGS scorer, or a pinned replay."""
    projection = Path(projection).resolve()
    audit = json.loads((projection / "pc.json").read_text())["audit"]
    rows = table(projection / "scores.tsv")
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    if checkout is not None:
        checkout = Path(checkout).resolve()
        sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=checkout, text=True).strip()
        if sha != SNIPAR_SHA:
            raise ValueError("Omit --checkout for this installation or replay commit " + SNIPAR_SHA)
        subprocess.run(["git", "diff", "--exit-code", "--quiet", "HEAD", "--", "snipar"], cwd=checkout, check=True)
        audit["snipar_sha"] = sha
    else:
        from importlib.metadata import version
        audit["snipar_version"] = version("snipar")
    map_flag = "--map" if checkout is None else "--parent-origin-map"
    subprocess.run([sys.executable, "-m", "snipar.scripts.pgs", str(out / "snipar"),
                    "--robust", "--vcf", str(Path(vcf).resolve()), "--vcf-pass-only",
                    "--no-quality-filter", map_flag, str(Path(mapfile).resolve()),
                    "--pedigree", str(projection / "pedigree.txt"), "--weights", str(projection / "weights.txt")],
                   cwd=checkout, check=True)
    pc, shift = audit["pc"], audit["snipar_center_shift"]
    # Only compare complete rows. Raw snipar scores can have different
    # masks for a child's dosage and transmission when calls are ambiguous.
    complete = {r["family"] for r in table(projection / "coverage.tsv") if int(r["n_used"]) == audit["matched"]}
    by_id = {r["child"]: r for r in rows}
    checks = {k: ([], []) for k in ("child", "parent", "transmitted")}
    with (out / "snipar.pgs.txt").open() as stream:
        for s in csv.DictReader(stream, delimiter=" "):
            r = by_id[s["IID"]]
            if r["family"] not in complete or r["x_" + pc] == "":
                continue
            checks["child"][0].append(float(s["proband"]) + shift)
            checks["child"][1].append(float(r["x_" + pc]))
            for j in "12":
                if not r["parent"+j]:
                    continue
                role = "paternal" if r["role"+j] == "father" else "maternal"
                for key, col, term, delta in (("parent", role, "p", shift),
                                              ("transmitted", role + "_haplotype", "t", shift/2)):
                    if s[col] != "NA" and math.isfinite(float(s[col])):
                        checks[key][0].append(float(s[col]) + delta)
                        checks[key][1].append(float(r[f"{term}{j}_{pc}"]))
    result = {key: _compare(a, b) for key, (a, b) in checks.items()}
    report = {"audit": audit, "snipar": result}
    (out / "comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return result
