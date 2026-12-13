"""Verify a native robust PGS run against its export and compare matched estimates."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from snipar.wfadmix.estimate import block, designs, load_scores, solve


_TERMS = {"siblings": "proband", "trio": "proband",
          "paternal_duo": "paternal_haplotype", "maternal_duo": "maternal_haplotype"}


def _read(path, key):
    with path.open() as stream:
        return {row[key]: row for row in csv.DictReader(stream, delimiter="\t")}


def _summary(model):
    fields = ("status", "children", "families", "warning")
    result = {k: model[k] for k in fields if k in model}
    if model["status"] == "ok":
        result.update(beta=model["beta"][0], se=model["se"][0])
    return result


def compare(directory, grm=None, sparse_thresh=.05):
    audit = json.loads((directory / "audit.json").read_text())
    path = directory / "matched.tsv"
    args = path, [audit["axis"]], audit["baseline"], audit["covariates"]
    rows, y, f, x, p1, p2, t1, cov = load_scores(*args)
    blocks = designs(y, f, x, p1, p2, t1, cov)
    sources = {"siblings": blocks["sibs_only"], "trio": blocks["trios"]}
    for role, name in (("father", "paternal_duo"), ("mother", "maternal_duo")):
        mask = np.array([r["role1"] == role and not r["parent2"] for r in rows])
        sources[name] = [block(t1[mask] - p1[mask]/2, y[mask], f[mask],
                               np.hstack([p1[mask], cov[mask]]))]

    native = _read(directory / "native.robust.designs.txt", "design")
    effects = _read(directory / "native.effects.txt", "statistic")
    vcov = _read(directory / "native.robust.vcov.txt", "design")
    names = list(vcov)
    if set(names) != set(audit["design_children"]):
        raise ValueError("Native fit skipped a nonempty design. Inspect native.robust.designs.txt")
    sigma = np.array([[float(vcov[i][j]) for j in names] for i in names])
    weights = np.linalg.solve(sigma, np.ones(len(names)))
    variance = 1/weights.sum()
    weights *= variance
    by_design = {}
    beta = []
    for i, name in enumerate(names):
        fitted = solve(sources[name])
        n = audit["design_children"][name]
        if (native[name]["status"] != "ok" or int(native[name]["n"]) != n or
                fitted.get("children") != n):
            raise ValueError(f"Unmatched design {name}")
        estimate = effects[f"robust.{name}.{_TERMS[name]}"]
        beta.append(float(estimate["est"]))
        se = float(estimate["SE"])
        np.testing.assert_allclose([float(native[name]["meta_weight"]), se],
                                   [weights[i], np.sqrt(sigma[i, i])], rtol=1e-8, atol=1e-10)
        by_design[name] = dict(children=n, native_beta=beta[-1], native_model_se=se,
                               native_weight=weights[i], ols_cr1=_summary(fitted))
    estimate, se = [float(effects["robust.direct"][key]) for key in ("est", "SE")]
    np.testing.assert_allclose([estimate, se], [weights @ beta, np.sqrt(variance)],
                               rtol=1e-8, atol=1e-10)
    result = dict(export=audit, native_beta=estimate, native_model_se=se,
                  ols_cr1=_summary(solve(blocks["pooled"])), designs=by_design)
    if grm:
        from snipar.wfadmix.grm import fit_grm
        fit = fit_grm(*args, grm=grm, sparse_thresh=sparse_thresh)
        result["sparse_gls"] = _summary(fit["models"]["pooled"])
        result["sparse_gls"]["warnings"] = fit["warnings"]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, required=True, help="Export directory with native.* outputs")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--grm", help="If the native fit used --grm, supply the same file")
    parser.add_argument("--sparse-thresh", type=float, default=.05)
    args = parser.parse_args()
    result = compare(args.export, args.grm, args.sparse_thresh)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
