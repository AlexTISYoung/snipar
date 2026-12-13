"""Finite moment identities, held-out aggregates and end-to-end moderator fits."""
import csv
import json
import sqlite3
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import chi2

from snipar import rdr_axc as ax, rdr_blocks
from snipar.scripts.rdr import main
from test_rdr_pooled_stream import design_at


def test_moderation_dyads_are_independent_of_buffer_boundaries():
    h = np.array([0, 0, 1, 1, 2, 2])
    i = np.array([0, 0, 1, 3, 2, 4, 4])
    j = np.array([2, 3, 2, 1, 4, 3, 0])
    q = np.array([0.2, -0.1, 0.3, 0.2, 0.4, -0.3, 0.3])
    r = np.arange(7) / 7.0
    e = np.arange(6) + 0.1

    def dyads(n):
        return list(
            ax._dyads(
                (
                    (i[k : k + n], j[k : k + n], None, q[k : k + n], r[k : k + n])
                    for k in range(0, len(q), n)
                ),
                h,
                e,
            )
        )

    m = np.array([-1.0, 0.3, 1.2])
    for n in [1, 2, 3, 5, 7]:
        b = ax.between(dyads(n), m, m)
        assert b["n"] == 3
        x = np.column_stack((np.ones(len(i)), m[h[i]] + m[h[j]], m[h[i]] * m[h[j]]))
        v = x * (q * e[i] * e[j])[:, None]
        units = np.array([v[:4].sum(0), v[4:6].sum(0), v[6]])
        np.testing.assert_allclose(x.T @ (x * (q * r)[:, None]), b["stage"])
        np.testing.assert_allclose(units.sum(0), b["rhs"])
        np.testing.assert_allclose(units.T @ units, b["meat"])


def test_conditional_product_identity_and_original_scale():
    # A single unobserved allele is shared by two untyped parents.
    # Its conditional mean is zero and its conditional variance is one.
    a = np.array([-0.6, -0.2, 0.4, 1.2])
    left, right = np.triu_indices(4, 1)
    v = np.array([0.5, 0.3, 0.0, 0.1])
    c = {(i, j): v[i] * v[j] for i, j in zip(left, right)}
    x, t = ax._cross_moments(left, right, a, a, c)
    posterior = np.stack([a - v, a + v])
    joint = (posterior[:, left] * posterior[:, right]).mean(0)
    np.testing.assert_allclose(t[:, 2], joint)
    assert not np.allclose(x[:, 2], joint)
    theta = np.array([0.25, -0.04, 0.16])
    fit = ax.between([(left, right, t @ theta, np.ones(len(left)), np.ones(len(left)))], a, a, c)
    np.testing.assert_allclose(np.linalg.solve(fit["stage"], fit["rhs"]), theta)
    wrong = ax.between([(left, right, t @ theta, np.ones(len(left)), np.ones(len(left)))], a, a)
    assert np.max(abs(np.linalg.solve(wrong["stage"], wrong["rhs"]) - theta)) > 0.001
    # Changing the input unit changes the two slope coefficients.
    scaled = ax.between(
        [(left, right, t @ theta, np.ones(len(left)), np.ones(len(left)))],
        a * 2,
        a * 2,
        {k: z * 4 for k, z in c.items()},
    )
    np.testing.assert_allclose(np.linalg.solve(scaled["stage"], scaled["rhs"]), theta / [1, 2, 4])


def test_unweighted_sibling_moment_uses_posterior_second_moment():
    home = np.repeat(np.arange(32), 2)
    i = np.arange(0, 64, 2)
    d = np.linspace(0.38, 0.61, len(i))
    m = np.linspace(-1.0, 1.0, len(i))
    v = np.linspace(0.01, 0.45, len(i))
    e = np.random.default_rng(3).normal(size=len(home))
    w = ax.within((i, i + 1, d), home, e, m, v, independent=False)
    assert w["stage"].shape == (1, 4)
    q = d - d.mean()
    np.testing.assert_allclose(
        w["stage"][0] / w["stage"][0, 0],
        [1, np.average(2 * m, weights=q * q), np.average(m * m + v, weights=q * q), 1],
        atol=1e-13,
    )
    assert ax.within((i, i + 1, d), home, e, m, None, False) is None
    # Here sharing is exactly linear in m, so projecting off 1,m,m^2 removes two directions.
    assert ax.within((i, i + 1, d), home, e, m, np.zeros(len(m)), True)["stage"].shape == (1, 4)
    shuffled = np.random.default_rng(8).permutation(d)
    assert ax.within((i, i + 1, shuffled), home, e, m, np.zeros(len(m)), True)["stage"].shape == (3, 4)


def test_weak_stage_and_invalid_inputs():
    y = np.array([0, 1] * 15)
    with pytest.raises(ValueError, match="quantitative"):
        ax.residuals(y, np.empty((len(y), 0)), np.arange(len(y)))
    with pytest.raises(ValueError, match="singular"):
        ax._fit("test", np.ones(3), np.ones((3, 3)), np.eye(3), np.zeros(3), 0.01, 1)
    with pytest.raises(ValueError, match="distinct-family"):
        ax.between([], np.ones(2), np.ones(2))


def test_family_files_and_posterior_covariance(tmp_path):
    path = tmp_path / "a"
    families = np.array(["x", "x", "y"])
    ids = np.array(["p", "q", "r"])
    path.write_text("FID IID parental\nf p 1\nf q 1\ng r 2\n")
    v = ax.exposure(path, "midparent", families, ids, parental=True)
    np.testing.assert_allclose(v[2], [0.5, 1])
    path.write_text("id score\np .3\nq .4\nr .5\n")
    with pytest.raises(ValueError, match="one common"):
        ax.exposure(path, "score", families, ids)
    path.write_text("family_id1 family_id2 score\nx y .8\n")
    with pytest.raises(ValueError, match="Invalid posterior"):
        ax._posterior_pairs(path, "score", np.array(["x", "y"]), np.array([0.1, 0.1]))
    np.testing.assert_equal(
        ax._posterior_pairs(path, "score", np.array(["x", "y"]), np.ones(2)), {(0, 1): 0.8}
    )


def test_axc_standalone_and_joint_reuse_same_design(tmp_path):
    d = design_at(tmp_path, complete_pairs=True)
    with sqlite3.connect(d.out) as con:
        rows = con.execute("select family,id,mode from people order by person").fetchall()
    scores = tmp_path / "c"
    pgs = tmp_path / "family.pgs.txt"
    rng = np.random.default_rng(994)
    mu = {f: rng.normal() for f in sorted({a for a, _, _ in rows})}
    modes = {f: b for f, _, b in rows}
    scores.write_text(
        "family_id C P P_var binary\n"
        + "".join(f"{f} {v} {v} {0. if modes[f]=='trio' else .1} {int(v>0)}\n" for f, v in mu.items())
    )
    pgs.write_text(
        "FID IID paternal maternal\n" + "".join(f"{f} {i} {mu[f]} {mu[f]}\n" for f, i, _ in rows)
    )
    args = ["--phenotypes", str(tmp_path / "ph"), "--covariates", "age", "--trait", "y"]
    mod = ["--moderators", str(scores), "--moderator", "C", "P", "binary", "--imputed", "P"]
    main(["joint12", "--design", str(d.out), *args, *mod, "--out", str(tmp_path / "a")])
    packed = tmp_path / "packed"
    rdr_blocks.pack(d.out, packed)
    main(["axc", "--design", str(packed), *args, *mod, "--out", str(tmp_path / "b")])
    main(["axc", "--design", str(packed), *args, "--parental-pgs", str(pgs), "--out", str(tmp_path / "c1")])

    def load(name):
        return json.loads((tmp_path / (name + ".axc.json")).read_text())["analyses"]

    a, b = load("a"), load("b")
    assert [v["moderator"] for v in a] == ["C", "P", "binary"]
    assert a[1]["duo_families_with_zero_moderator_instrument"] > 0
    for left, right in zip(a, b):
        assert len(left["fits"]) == 2
        for model, ref in zip(left["fits"], right["fits"]):
            est = np.array([k["estimate"] for k in model["rows"]])
            cov = np.array(model["covariance"])
            assert min(np.linalg.eigvalsh(cov)) > 0.0
            np.testing.assert_allclose(np.array(model["coefficients"]) @ model["rhs"], est)
            np.testing.assert_allclose(cov, ref["covariance"], atol=1e-10)
            np.testing.assert_allclose(np.diag(cov), [k["working_se"] ** 2 for k in model["rows"]])
            np.testing.assert_allclose(
                model["axc_p"], chi2.sf(est[1:3] @ np.linalg.solve(cov[1:3, 1:3], est[1:3]), 2)
            )
    (s,) = load("c1")
    assert len(s["fits"]) == 1 and "posterior variance" in s["sibling_limit"]
    np.testing.assert_allclose(s["fits"][0]["rhs"], b[1]["fits"][0]["rhs"])
    with (tmp_path / "a.axc.tsv").open() as f:
        assert len(list(csv.DictReader(f, delimiter="\t"))) == 3 * (3 + 4)
    with (tmp_path / "a.axc_covariance.tsv").open() as f:
        assert len(list(csv.DictReader(f, delimiter="\t"))) == 3 * (9 + 16)


def test_repeated_zero_posterior_covariance_is_a_duplicate(tmp_path):
    source = tmp_path / "cov.tsv"
    source.write_text("family_id1 family_id2 score\nx y 0\ny x .02\n")
    with pytest.raises(ValueError, match="Duplicate"):
        ax._posterior_pairs(source, "score", np.array(["x", "y"]), np.ones(2))


def test_proxy_for_the_sibling_equation_uses_two_posterior_moments():
    rng = np.random.default_rng(1881)
    home = np.repeat(np.arange(41), 2)
    i = np.arange(0, len(home), 2)
    family_mean = rng.normal(size=len(i))
    proxy = 0.3 * family_mean + rng.normal(size=len(i))
    var = rng.uniform(0.0, 0.4, size=len(i))
    r = rng.uniform(0.3, 0.7, size=len(i))
    t = np.array([0.25, 0.05, 0.1, 0.13])
    response = np.column_stack([np.ones_like(r), 2 * family_mean, family_mean**2 + var, np.ones_like(r)])
    raw = (r - r.mean()) * (response @ t) - 4 + 0.01 * proxy
    e = np.zeros(len(home))
    e[i] = np.sqrt(-2 * raw)
    w = ax.within((i, i + 1, r), home, e, family_mean, var, False, proxy=proxy)
    np.testing.assert_allclose(w["rhs"], w["stage"] @ t, atol=1.0e-12)
    assert w["stage"].shape == (3, 4)
    q = ax.within((i, i + 1, r), home, e, family_mean, var, False, proxy=np.zeros(len(i)))
    assert q["stage"].shape == (1, 4)


def test_use_only_observed_parent_as_proxy_and_verify_pgs_status(tmp_path):
    d = design_at(tmp_path, complete_pairs=True)
    with sqlite3.connect(d.out) as con:
        rows = con.execute("select family,id,mode from people order by person").fetchall()
        total = con.execute("select count(*) from sib_pairs").fetchone()[0]
    rng = np.random.default_rng(5117)
    center = 0.25
    parents = {f: rng.normal(size=2) for f in sorted({f for f, _, _ in rows})}
    txt = "FID IID FATHER_ID MOTHER_ID paternal maternal midparent_var\n"
    custom = "family_id P P_var P_proxy\n"
    for f, (a, b) in parents.items():
        kind = next(role for family, _, role in rows if family == f)
        first, second = {"sib": ("NA", "NA"), "duo": ("NA", "mom"), "trio": ("dad", "mom")}[kind]
        v = 0.0 if kind == "trio" else 0.24
        for ff, i, _ in rows:
            if f == ff:
                txt += f"{f} {i} {first} {second} {a} {b} {v}\n"
        proxy = {"sib": 0.0, "duo": (b - center) / 2, "trio": (a + b) / 2 - center}[kind]
        custom += f"{f} {(a+b)/2} {v} {proxy}\n"
    pg = tmp_path / "pgs"
    manual = tmp_path / "manual"
    manual.write_text(custom)

    def fit(tag, src):
        prefix = tmp_path / tag
        main(
            [
                "axc",
                "--design",
                str(d.out),
                "--phenotypes",
                str(tmp_path / "ph"),
                "--trait",
                "y",
                "--moderator-center",
                str(center),
                *src,
                "--out",
                str(prefix),
            ]
        )
        return json.loads(Path(str(prefix) + ".axc.json").read_text())["analyses"][0]

    pgs = ["--parental-pgs", str(pg)]
    pg.write_text(txt)
    g = fit("auto", pgs)
    v = fit("ext", ["--moderators", str(manual), "--moderator", "P", "--imputed", "P"])
    assert (
        g["parental_proxy"] == "observed_parent_pgs" and v["parental_proxy"] == "external_pretransmission"
    )
    assert g["sibling_pairs_used"] == total and g["sibling_moments"] == 3
    assert g["duo_families_with_zero_moderator_instrument"] == 0
    for a, b in zip(g["fits"], v["fits"]):
        np.testing.assert_allclose(a["first_stage"], b["first_stage"], atol=1.0e-12)
        np.testing.assert_allclose(a["covariance"], b["covariance"], atol=1.0e-10)
    pg.write_text("\n".join(row.rsplit(" ", 1)[0] for row in txt.splitlines()) + "\n")
    sub = fit("observed", pgs)
    assert 0 < sub["sibling_pairs_used"] < total
    np.testing.assert_allclose(g["fits"][0]["rhs"], sub["fits"][0]["rhs"], atol=1.0e-12)
    pg.write_text(txt.replace("NA mom", "dad mom"))
    with pytest.raises(SystemExit):
        fit("bad", pgs)
