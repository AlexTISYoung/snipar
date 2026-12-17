"""A separate design with R=Q only on duo–trio rows supplies an exact reference."""
import csv
import json
import sqlite3

import numpy as np

from snipar.rdr_power.cli import main
from snipar.rdr_reml_grm import build
from test_rdr import check


def test_squared_duo_trio_full_estimator_and_group_deletions(tmp_path):
    # Retain an estimable trio likelihood on each of the three deletions.
    check(tmp_path,nclans=48)
    hbd = tmp_path / "hbd"
    hbd.write_text("id\tchrom\tstart_cm\tend_cm\n")
    grm = tmp_path / "grm.npz"
    build(tmp_path / "gen", tmp_path / "seg", tmp_path / "mask", hbd, grm)
    base, reference = tmp_path / "out", tmp_path / "reference.sqlite"
    with sqlite3.connect(base) as source, sqlite3.connect(reference) as dest:
        source.backup(dest)
        dest.execute("UPDATE cross_pairs SET r=q WHERE channel=5")
        d, b = source.execute("SELECT SUM(q*r), SUM(q*q) FROM cross_pairs WHERE channel=5").fetchone()
    assert not np.isclose(d, b)

    def fit(name, design, extra=()):
        prefix = tmp_path / name
        main(["--design", str(design), "--grm", str(grm), "--phenotypes", str(tmp_path / "ph"),
              "--trait", "y", "--covariates", "age", "--jackknife-groups", "3", "--out", str(prefix),
              *extra], joint12=True)
        with prefix.with_suffix(".estimates.tsv").open() as stream:
            results = {row["method"]: row for row in csv.DictReader(stream, delimiter="\t")}
        return results, json.loads(prefix.with_suffix(".qc.json").read_text())

    _, old = fit("old", base)
    squared, new = fit("squared", base, ["--duo-trio-denominator", "q2"])
    expected, ref = fit("expected", reference)
    assert old["duo_trio_first_stage"]["method"] == "qr"
    assert new["duo_trio_first_stage"]["method"] == "q2"
    np.testing.assert_allclose([new["duo_trio_first_stage"][k] for k in ("sum_qr", "sum_q2", "qr_over_q2")],
                               [d, b, d / b])
    for name, value in new["components"].items():
        target = old["components"][name] * (d / b if name == "duo_trio" else 1)
        np.testing.assert_allclose(value, target, atol=1e-10)
    for key in ("weights", "jackknife_h2"):
        assert squared.keys() == expected.keys()
        for name in new[key]:
            obs, target = new[key][name], ref[key][name]
            if key == "weights":
                assert obs.keys() == target.keys()
                obs, target = list(obs.values()), list(target.values())
            np.testing.assert_allclose(obs, target, atol=1e-9)
    for name, row in squared.items():
        fields = ("h2", "working_se", "jackknife_se", "lower_95", "upper_95")
        np.testing.assert_allclose([float(row[k]) for k in fields],
                                   [float(expected[name][k]) for k in fields], atol=1e-9)
