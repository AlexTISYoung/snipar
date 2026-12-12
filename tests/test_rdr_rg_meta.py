"""Meta-analysis of coefficient triples, including nonpositive site estimates."""
import csv
import json
import numpy as np
import pytest

from snipar import rdr_rg_meta as meta
from snipar.scripts.rdr import main


def examples():
    rng = np.random.default_rng(331)
    g = rng.normal(scale=0.025, size=(5, 3)) + np.array([0.1, -0.04, 0.2])
    g[2, 0] = -0.015
    a = rng.normal(scale=0.02, size=(len(g), 3, 3))
    v = a @ a.transpose(0, 2, 1) + 0.004 * np.eye(3)
    return g, v, [2000, 1330, 1546, 4000, 8500]


def test_meta_gls_full_stack_and_gradient():
    g, v, n = examples()
    ans, w = meta.combine(g, v, n)
    y = g.ravel()
    X = np.tile(np.eye(3), (len(g), 1))
    V = np.zeros((len(y), len(y)))
    for j, c in enumerate(v):
        V[j * 3 : j * 3 + 3, j * 3 : j * 3 + 3] = c
    cov = np.linalg.inv(X.T @ np.linalg.solve(V, X))
    point = cov @ X.T @ np.linalg.solve(V, y)
    residual = y - X @ point
    got, C, _ = meta.unpack(dict(n=sum(n), **ans))
    np.testing.assert_allclose(got, point)
    np.testing.assert_allclose(C, cov)
    np.testing.assert_allclose(w.sum(axis=0), np.eye(3), atol=1.0e-12)
    assert ans["Q"] == pytest.approx(residual @ np.linalg.solve(V, residual))
    assert ans["Q_df"] == 12
    r = point[1] / np.sqrt(point[0] * point[2])
    grad = np.array([-0.5 * r / point[0], 1 / np.sqrt(point[0] * point[2]), -0.5 * r / point[2]])
    assert ans["rg"] == pytest.approx(r)
    assert ans["se_rg"] == pytest.approx(np.sqrt(grad @ cov @ grad))


def test_size_weighted():
    g, v, n = examples()
    a, w = meta.combine(g, v, n, weighting="participants")
    got, c, _ = meta.unpack(dict(n=sum(n), **a))
    q = np.array(n) / sum(n)
    np.testing.assert_allclose(got, q @ g)
    np.testing.assert_allclose(c, np.einsum("k,kij->ij", q * q, v))
    g[:, 0] = -0.05
    a, w = meta.combine(g, v, n)
    assert a["rg"] is None and a["h2_1"] < 0 and np.isfinite(a["c12"])
    with pytest.raises(ValueError, match="weighting"):
        meta.combine(g, v, n, weighting="unknown")
    v[0, 1, 0] = v[0, 0, 1] = 5
    with pytest.raises(ValueError, match="indefinite"):
        meta.combine(g, v, n)


def site(root, label, i, reverse=False, target="snp_sum"):
    folder = root / label
    folder.mkdir()
    g, v, n = examples()
    if reverse:
        g = g[:, ::-1]
        v = v[:, ::-1, ::-1]
    with (folder / "correlations.tsv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=meta.FIELDS, delimiter="\t")
        w.writeheader()
        for k in ["b", "c"] if i == 0 else ["b"]:
            a, b = (k, "a") if reverse else ("a", k)
            w.writerow(
                dict(
                    trait1=a,
                    trait2=b,
                    n=n[i],
                    **dict(zip(meta.COEFFICIENTS, g[i])),
                    **{"se_" + name: e for name, e in zip(meta.COEFFICIENTS, np.sqrt(np.diag(v[i])))},
                    **dict(zip(meta.OFF_DIAGONAL, v[i][meta.TRIU])),
                )
            )
    (folder / "qc.json").write_text(
        json.dumps(
            dict(
                format="snipar-snp-rg-v1",
                estimated=1 + int(i == 0),
                markers={"typed": 20 + i},
                target=target,
                between_only=False,
                fixed_ibd=False,
            )
        )
    )


def test_cli_reversed_missing_and_negative(tmp_path):
    for i in range(5):
        site(tmp_path, str(i), i, reverse=i % 2)
    p = tmp_path / "sites.tsv"
    p.write_text("cohort\tresults\n" + "".join(f"C{i}\t{i}\n" for i in range(5)))
    out = tmp_path / "pooled"
    command = ["snp-rg-meta", "--sites", str(p), "--out", str(out)]
    main(command)
    row = list(csv.DictReader((out / "pooled.tsv").open(), delimiter="\t"))[0]
    assert row["trait1"] == "a" and row["trait2"] == "b"
    assert row["cohorts"] == "5" and row["nonpositive_sites"] == "1"
    assert float(row["rg"]) == pytest.approx(meta.combine(*examples())[0]["rg"])
    assert (out / "omitted.tsv").read_text().splitlines()[1] == "a\tc\t1"
    assert len((out / "weights.tsv").read_text().splitlines()) == 6
    with pytest.raises(FileExistsError):
        main(command)
    p.write_text("cohort\tresults\nA\t0\nB\t0\n")
    with pytest.raises(ValueError, match="Repeated"):
        meta.read_sites(p)
    site(tmp_path, "X", 1, target="total")
    p.write_text("cohort\tresults\nA\t0\nB\tX\n")
    with pytest.raises(ValueError, match="Different"):
        meta.read_sites(p)
