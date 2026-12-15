"""Phased ancestry export, including a real run of the native robust CLI."""

import csv
import json
import subprocess
import sys

import numpy as np
import pytest

from snipar.wfadmix.pgs_bridge import export_pgs, main


def _row(f, child, role="mother", trio=False, x=.45, p=.62, t=.18, y=168., age=40.):
    r = dict(family=f, child=child, parent1=f+"p" if role else "", parent2=f+"q" if trio else "",
             role1=role, role2=("mother" if role == "father" else "father") if trio else "",
             y=y, age=age)
    for key, value in zip(("x", "p1", "p2", "t1"), (x, p if role else None,
                                                   .31 if trio else None, t if role else None)):
        r[key+"_A"] = "" if value is None else value
        r[key+"_B"] = "" if value is None else (.5 if key == "t1" else 1) - value
        r[key+"_coverage"] = 0 if value is None else 1
    return r


def _scores(tmp_path, rows):
    path = tmp_path / "scores.tsv"
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return path


def _read(path, key, delimiter="\t"):
    with path.open() as stream:
        return {r[key]: r for r in csv.DictReader(stream, delimiter=delimiter)}


def test_bridge_roles_masks_and_units(tmp_path):
    rows = [_row("a", "001", "mother", trio=True, t=None), _row("b", "002", "father"),
            _row("c", "003", "mother"), _row("d", "004", "", x=.4), _row("e", "005", "unknown"),
            _row("d", "006", "", x=1), _row("d", "007", "", x=.6, age=""),
            _row("f", "008", "mother", t=None), _row("f", "009", "mother"),
            _row("g", "010", "", x=0), _row("h", "011", "father", trio=True),
            _row("i", "012", "unknown", trio=True)]
    path = _scores(tmp_path, rows)
    out = tmp_path / "export"
    main(["--scores", str(path), "--axis", "A", "--baseline", "B", "--out", str(out),
          "--covariates", "age"])
    audit = json.loads((out / "audit.json").read_text())
    assert audit["retained_children"] == 6
    assert audit["retained_families"] == 5
    assert audit["design_children"] == dict(siblings=2, trio=2, paternal_duo=1, maternal_duo=1)
    assert audit["excluded_children"] == dict(missing_outcome_proband_or_covariate=1,
        unknown_parent_role=2, family_parent_score_or_transmission_qc=2, no_complete_sibling=1)
    pg = _read(out / "scores.pgs.txt", "IID", " ")
    assert pg["001"]["MOTHER_ID"] == "ap"
    assert pg["001"]["FATHER_ID"] == "aq"
    assert pg["001"]["maternal"] == pg["011"]["paternal"] == "0.62"
    assert pg["001"]["paternal"] == pg["011"]["maternal"] == "0.31"
    assert pg["002"]["paternal_haplotype"] == pg["003"]["maternal_haplotype"] == "0.18"
    assert pg["002"]["MOTHER_ID"] == pg["003"]["paternal_haplotype"] == "NA"
    assert pg["004"]["sibship"] == pg["006"]["sibship"] == "0.7"
    assert pg["004"]["FATHER_ID"] == pg["004"]["MOTHER_ID"] == "NA"
    assert set(pg) == {"001", "002", "003", "004", "006", "011"}
    assert list(pg) == list(_read(out / "matched.tsv", "child"))
    for filename in ("phenotype.txt", "covariates.txt"):
        assert list(pg) == list(_read(out / filename, "IID", " "))
    with pytest.raises(FileExistsError):
        export_pgs(path, "A", "B", out)


@pytest.mark.parametrize("extra,match", [
    ({"x_C": 0., "p1_C": 0., "p2_C": "", "t1_C": 0.}, "exactly two"),
    ({"t1_C": 0.}, "exactly two"),
    ({"t1_A": .4, "t1_B": .6}, "haploid scale"),
    ({"role2": "mother", "parent2": "other"}, "same role"),
    ({"child": "multiple tokens"}, "ID"),
    ({"parent1": "NA"}, "parent ID"),
    ({"role1": "unknown"}, "No eligible"),
    ({"role1": "typo"}, "Invalid parental role"),
])
def test_bridge_rejects_bad_inputs(tmp_path, extra, match):
    row = _row("f", "c")
    row.update(extra)
    with pytest.raises(ValueError, match=match):
        export_pgs(_scores(tmp_path, [row]), "A", "B", tmp_path / "export")


def test_bridge_conflicting_roles_and_duplicate_covariates(tmp_path):
    path = _scores(tmp_path, [_row("f", "c"), _row("f", "d", "father")])
    with pytest.raises(ValueError, match="Inconsistent"):
        export_pgs(path, "A", "B", tmp_path / "export")
    for bad in (["age", "age"], ["y"], ["x_A"]):
        with pytest.raises(ValueError, match="covariate"):
            export_pgs(path, "A", "B", tmp_path / "export", bad)


def _native_fixture(tmp_path):
    rng = np.random.default_rng(302)
    rows = []
    pairs = tmp_path / "relationships.seg"
    with pairs.open("w") as stream:
        print("ID1 ID2 PropIBD", file=stream)
        for i in range(80):
            f = f"fam{i}"
            role = ("mother", "father", "mother", "")[i % 4]
            trio = i % 4 == 0
            if i % 2 == 0:
                shared = rng.normal()
            else:
                print(f"id{i-1}a", f"id{i}a", .25, file=stream)
            print(f"id{i}a", f"id{i}b", .4, file=stream)
            p, q = rng.uniform(.2, .8, 2)
            family = rng.normal()
            for j in ("a", "b"):
                t = .5*p + rng.uniform(-.09, .09)
                x = t + .5*q + rng.uniform(-.09, .09)
                age = rng.uniform(20, 60)
                y = 145 + 10*x + .1*age + family + .6*(shared if j == "a" else rng.normal())
                row = _row(f, f"id{i}{j}", role, trio, x, p, t, y + rng.normal(scale=.4), age)
                if trio:
                    row.update(p2_A=q, p2_B=1-q)
                rows.append(row)
    return _scores(tmp_path, rows), pairs


def test_native_robust_cli_covariates_grm_and_axis_sign(tmp_path):
    pytest.importorskip("snipar.pgs_robust")
    path, pairs = _native_fixture(tmp_path)
    results = []
    for axis, baseline in (("A", "B"), ("B", "A")):
        out = tmp_path / axis
        export_pgs(path, axis, baseline, out, ["age"])
        subprocess.run([sys.executable, "-m", "snipar.scripts.pgs", str(out / "native"),
                        "--robust", "--pgs", str(out / "scores.pgs.txt"),
                        "--phenofile", str(out / "phenotype.txt"),
                        "--covar", str(out / "covariates.txt"), "--grm", str(pairs)],
                       check=True)
        fits = _read(out / "native.robust.designs.txt", "design")
        effects = _read(out / "native.effects.txt", "statistic")
        vcov = _read(out / "native.robust.vcov.txt", "design")
        assert len(vcov) == 4
        beta = []
        for name, group in fits.items():
            assert group["n"] == "40" and group["status"] == "ok"
            term = name[:-4] + "_haplotype" if name.endswith("_duo") else "proband"
            beta.append(float(effects[f"robust.{name}.{term}"]["est"]))
            assert f"robust.{name}.age" in effects
        sigma = np.array([[float(vcov[i][j]) for j in fits] for i in fits])
        weights = np.linalg.solve(sigma, np.ones(len(fits)))
        result = [float(effects["robust.direct"][k]) for k in ("est", "SE")]
        np.testing.assert_allclose(result, [weights @ beta / weights.sum(), weights.sum()**-.5])
        results.append(result)
    assert results[0][0] == pytest.approx(10., abs=3.)
    np.testing.assert_allclose(results[0], [-results[1][0], results[1][1]], rtol=1e-4)
