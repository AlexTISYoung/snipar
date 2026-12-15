"""Validate ordinary robust PGS scoring against known synthetic transmissions."""
import csv
import json
from pathlib import Path

from snipar.scripts.pgs import cli

from .pc_reference import _compare, project, table


def _check(path, rows, pc, shift):
    reference = {r["child"]: r for r in rows}
    checks = {k: ([], []) for k in ("child", "parent", "transmitted")}

    def add(key, observed, expected):
        checks[key][0].append(observed)
        checks[key][1].append(expected)

    with path.open() as stream:
        reader = csv.DictReader(stream, delimiter=" ")
        # The historical tabulation used the proband mean. A supplied A1_FREQ
        # instead centres the jointly callable scores on the training panel.
        shared = "shared_proband" in reader.fieldnames
        prefix = "shared_" if shared else ""
        if shared:
            shift = 0.
        for s in reader:
            r = reference.pop(s["IID"])
            add("child", float(s[prefix + "proband"]) + shift, r["x_" + pc])
            for j in "12":
                if not r["parent" + j]:
                    continue
                side = "paternal" if r["role" + j] == "father" else "maternal"
                add("parent", float(s[prefix + side]) + shift, r[f"p{j}_{pc}"])
                add("transmitted", float(s[prefix + side + "_haplotype"]) + shift/2, r[f"t{j}_{pc}"])
    if reference:
        raise ValueError("Missing children in the robust score comparison")
    return {key: _compare(a, b) for key, (a, b) in checks.items()}


def compare(out, *, vcf=None):
    """Run the two fixed toy PCs. Only the independent calculation sees the known origins."""
    out = Path(out)
    examples = Path(__file__).resolve().parents[1] / "examples"
    panel = examples / "pc"
    work = examples / "workbench"
    if vcf is None:
        vcf = work / "prepared/phased.vcf"
    families = list(table(work / "prepared/families.tsv"))
    # Workbench masks some parental roles. Restore the simulated roles to check
    # every typed transmission, including single-mother and single-father duos.
    for row in families:
        for j in "12":
            parent = row["parent" + j]
            if parent:
                row["role" + j] = "mother" if parent.endswith("_P1") else "father"

    reference = {}
    for pc in ("PC1", "PC3"):
        ref = out / "reference" / pc
        reference[pc] = project(vcf, families, work / "truth_origins.tsv", panel / "loadings.tsv", pc, ref)

    cli([str(out / "axes"), "--robust", "--vcf", str(vcf), "--vcf-pass-only", "--no-quality-filter",
         "--map", str(panel / "map_@.txt"), "--pedigree", str(out / "reference/PC1/pedigree.txt"),
         "--weights", str(panel / "PC1.weights.txt"), "--weights", str(panel / "PC3.weights.txt")])
    report = {}
    for pc, (rows, audit) in reference.items():
        report[pc] = _check(out / f"axes.{pc}.pgs.txt", rows, pc, audit["snipar_center_shift"])
    (out / "comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return report
