"""Direct enumeration of the parental randomization and masked-sibship limits."""
import sqlite3
from itertools import product
import numpy as np
import pytest

from snipar import rdr_balance as check
from snipar.scripts.rdr import main


def test_exact_sign_covariance_with_repeated_families():
    rng = np.random.default_rng(7021)
    f = np.array([0, 0, 0, 1, 1, 2, 2])
    g = np.array([1, 1, 3, 2, 3, 3, 3])
    q, r, b, u, v = rng.normal(size=(5, len(f)))
    r[[0, 3]] = 0.0
    score = check.ComplementMoments(4)
    score.update(f, g, q, r, b, u, v)
    res = score.summary()
    assert res["zero_child_pairs"] == 2
    assert res["zero_child_fraction"] == pytest.approx(q[r == 0] @ q[r == 0] / (q @ q))
    out = []
    for signs in product((-1.0, 1.0), repeat=4):
        a = np.array(signs)[f]
        j = np.array(signs)[g]
        qi = a * j * q
        ui, vi = b + a * (u - b), b + j * (v - b)
        out.append([qi.sum(), qi @ b, qi @ ui, qi @ vi, qi @ (ui + vi), qi @ (ui + vi - b)])
    d = np.array(out) / (q @ q)
    np.testing.assert_allclose(d.mean(axis=0), 0.0, atol=2.0e-15)
    for k, name in enumerate(
        ["signed", "parent", "child1_parent2", "child2_parent1", "child_parent_sum", "response_difference"]
    ):
        assert d[:, k].std() == pytest.approx(res[name + "_sign_sd"])
        assert d[-1, k] == pytest.approx(res[name + "_ratio"])


def make_cache(con):
    rng = np.random.default_rng(4511)
    con.executescript(
        """
    CREATE TABLE trio_offspring(person INTEGER,k INTEGER,p INTEGER,m INTEGER);
    CREATE TABLE people(person INTEGER,id TEXT,family TEXT);
    CREATE TABLE trio_kin(i INTEGER,j INTEGER,r REAL);
    CREATE TABLE trio_lineage(i INTEGER,j INTEGER);
    """
    )
    k = 0
    for i, n in enumerate([2, 3, 2, 1, 1]):
        for j in range(n):
            con.execute("INSERT INTO people VALUES(?,?,?)", (k, "C" + str(k), "f" + str(i)))
            con.execute("INSERT INTO trio_offspring VALUES(?,?,?,?)", (k, k, 20 + 2 * i, 21 + 2 * i))
            k += 1
    x = rng.uniform(0, 0.04, size=(30, 30))
    x += x.T
    con.executemany(
        "INSERT INTO trio_kin VALUES(?,?,?)",
        [(i, j, float(x[i, j])) for i in range(30) for j in range(i + 1, 30)],
    )
    return x


def test_held_out_sampling_and_cache(tmp_path):
    design = tmp_path / "test.sqlite"
    with sqlite3.connect(design) as c:
        x = make_cache(c)
        homes = check._analysis_rows(c, 444, 0)
        _, R, B, U, SS, ST = check._matrices(c, homes)
        whole = np.eye(len(x))
        g = np.stack([whole[group[0][2]] for group in homes])
        p = np.stack([whole[list(group[0][3:])].mean(0) for group in homes])
        mean = np.stack([whole[[row[2] for row in group]].mean(0) for group in homes])
        i, j = np.triu_indices(len(g), k=1)
        for a, b in (
            (R, g @ x @ g.T),
            (B, p @ x @ p.T),
            (U, g @ x @ p.T),
            (SS, (g - mean) @ x @ (g - mean).T),
            (ST, (g - mean) @ x @ (g - p).T),
        ):
            np.testing.assert_allclose(a[i, j], b[i, j], atol=5.0e-15)
        c.execute("INSERT INTO trio_lineage VALUES (0,2)")
        assert check.cache_checks(c, seed=444, max_families=0)["siblings"]["eligible_pairs"] == 2
    out = check.run(design, max_families=0)
    assert out["trios"]["eligible_pairs"] == 9
    assert out["trios"]["full_response"] == pytest.approx(1)
    assert out["matched_trios"]["families"] == 3
    assert out == check.run(design, max_families=0)
    assert check.run(design, max_families=3)["trios"]["families"] == 3
    dest = tmp_path / "balance.tsv"
    assert main(["balance", "--design", str(design), "--out", str(dest)]) == 0
    assert len(dest.read_text().splitlines()) == 5
    with pytest.raises(ValueError, match="at least two"):
        check.run(design, max_families=1)


def test_zeros_and_invalid_pairs():
    r = check.ComplementMoments(2)
    r.update([0], [1], [0], [1], [0], [0], [0])
    assert r.summary()["parent_ratio"] is None
    with pytest.raises(ValueError, match="distinct"):
        r.update([0], [0], [1], [1], [0], [0], [0])


def test_parent_pair_that_are_siblings_restores_segment_source():
    # A family-level substitution changes B even for distinct index children.
    with sqlite3.connect(":memory:") as db:
        x = make_cache(db)
        fallback = check.cache_checks(db, stratify=True)
        assert fallback["trios"]["source"] == "trio_legacy"
        with pytest.raises(ValueError, match="Rebuild design"):
            check.cache_checks(db, source="segments")
        db.execute("CREATE TABLE trio_segment_overrides(i INTEGER,j INTEGER,r REAL)")
        db.execute("INSERT INTO trio_segment_overrides VALUES(20,22,?)", (x[20, 22],))
        db.execute("UPDATE trio_kin SET r=.5 WHERE i=20 AND j=22")
        used = check.cache_checks(db, stratify=True)
        forced = check.cache_checks(db, source="trio")
        assert used["trios"]["source"] == "segments"
        assert forced["trios"]["source"] == "trio"
        assert forced["trios"]["sum_q2"] != pytest.approx(fallback["trios"]["sum_q2"])
        for label, row in used.items():
            assert row["sum_q2"] == pytest.approx(fallback[label]["sum_q2"])
        for name in ["eligible_pairs", "sum_q2", "sum_qr", "signed_sum"]:
            assert sum(
                used[k][name] for k in ["matched_trios", "both_single", "one_single"]
            ) == pytest.approx(used["trios"][name])
