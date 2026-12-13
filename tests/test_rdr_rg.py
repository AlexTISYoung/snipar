"""Independent direct products, Wick covariance, missingness and CLI tests."""
import csv
import json
from itertools import combinations

import numpy as np
import pytest

from snipar import rdr_rg as rg, rdr_rg_cli as cli, rdr_snp_fit as univ
from snipar.scripts.rdr import main
from test_rdr_snp_stream import synthetic


@pytest.mark.parametrize(
    "joint,between,b", [(False, False, 1), (False, True, 2), (True, True, 1), (True, False, 2)]
)
def test_every_trace_and_polarization(tmp_path, joint, between, b):
    y, x, f, bins, order, excl, ibd = synthetic(bins=b)
    n = len(y)
    Y = np.c_[y, y**2, -2 * y + 0.3 * y**2]
    use = ibd if joint else None
    target = "total" if joint else "snp_sum"
    bank = rg.prepare(
        Y,
        x,
        f,
        bins,
        order,
        excl,
        ibd=use,
        probes=0,
        between_only=between,
        target=target,
        tile_mib=0.12,
        buffer_mib=0.13,
    )
    assert bank.qc["tiles"] > 1
    z = np.c_[np.ones(n), x]
    P = np.eye(n) - z @ np.linalg.solve(z.T @ z, z.T)
    home = (f[:, None] == f).astype(float)
    w = 0.8 * np.eye(n) + 0.2 * home
    wi = np.linalg.inv(w)
    scores = []
    raw = []
    if joint:
        raw.append(ibd[0].toarray())
        scores.append(ibd[1])
    for _, K, Q in bins:
        k = K[np.ix_(order, order)].astype(float)
        q = Q[np.ix_(order, order)].astype(float)
        raw.append(k)
        q[home > 0] = 0
        for i, j in excl:
            q[np.ix_(f == i, f == j)] = q[np.ix_(f == j, f == i)] = 0
        scores.append(wi @ q @ wi)
        if not between:
            i, j = np.where(np.triu(home, 1))
            c = np.eye(n)[i] - np.eye(n)[j]
            dis = np.diag(c @ k @ c.T) * 0.5
            scores.append(0.5 * c.T @ np.diag(dis - dis.mean()) @ c)
    scores += [wi, wi @ home]
    raw = [k / (np.trace(k) / n - k.mean()) for k in raw] + [np.eye(n), home]
    scores = [P @ a @ P for a in scores]
    G = np.array([[np.trace(a @ w @ b @ w) for a in scores] for b in scores])
    D = np.array([[np.trace(a @ k) for k in raw] for a in scores])
    R = D.T @ np.linalg.inv(G)
    influence = np.linalg.solve(R @ D, R)[:-2].sum(axis=0)
    A = np.einsum("i,ijk->jk", influence, scores)
    test = Y @ np.diag(1 / bank.sd)
    np.testing.assert_allclose(bank.genetic, test.T @ A @ test, atol=2.0e-8)
    for j, t in enumerate((A, P / n)):
        for l, v in enumerate((A, P / n)):
            truth = np.array([[np.trace(t @ a @ v @ c) for a in raw] for c in raw])
            np.testing.assert_allclose(bank.traces[j, l], truth, atol=2.0e-9)

    def score(t):
        h, d = univ.estimate(
            t, x, f, bins, order, excl, tmp_path, ibd=use, between_only=between, tile_bytes=2**20
        )
        return h[target] * d["vp"]

    result = bank.pair(0, 1)
    assert result["v1"] == pytest.approx(score(y), abs=1.0e-7)
    assert result["g12"] == pytest.approx(0.25 * (score(y + y**2) - score(y - y**2)), abs=1.0e-7)


def test_two_wick_pairings_match_stacked_traits():
    rng = np.random.default_rng(987)
    n = 31
    L = rng.normal(size=(3, n, 20))
    K = L @ L.transpose(0, 2, 1) / 20
    w = rng.normal(size=(3, 2, 2))
    theta = w @ w.transpose(0, 2, 1)
    A = rg._sym(rng.normal(size=(2, n, n)))
    V = sum(np.kron(t, k) for t, k in zip(theta, K))
    scores = []
    for (i, j), a in zip([(0, 0), (0, 1), (1, 1), (0, 0), (1, 1)], A[[0, 0, 0, 1, 1]]):
        m = np.zeros((2, 2))
        m[i, j] = 1.0
        scores.append(np.kron(rg._sym(m), a))
    want = 2 * np.array([[np.trace(a @ V @ b @ V) for a in scores] for b in scores])
    bank = np.array([[[[np.trace(a @ k @ b @ l) for k in K] for l in K] for a in A] for b in A])
    np.testing.assert_allclose(rg.product_covariance(bank, theta), want, atol=1.0e-8)


def test_psd_fit_and_validity_flags():
    d = np.eye(2)
    rhs = np.array([[[1.0, 0.3], [0.3, 0.5]], [[2.0, 2.0], [2.0, -1.0]]])
    t, _ = rg.fit_covariance(d, rhs)
    np.testing.assert_allclose(t[0], rhs[0])
    assert np.linalg.eigvalsh(t).min() > -1.0e-14
    cov = np.eye(5) * 0.01
    r = rg.inference(np.array([0.35, -0.09, 0.27]), cov)
    assert r["status"] == "ok" and r["rg"] == pytest.approx(-0.09 / np.sqrt(0.35 * 0.27))
    weak = rg.inference(np.array([0.1, 0.01, 0.3]), cov)
    assert weak["weak"] and weak["joint_low"] == -1 and weak["joint_high"] == 1
    neg = rg.inference(np.array([-0.1, 0.1, 0.3]), cov)
    assert neg["rg"] is None and neg["se_rg"] is None and neg["c12"] == 0.1
    bad = rg.inference(np.array([0.5, 0.55, 0.5]), cov)
    assert bad["rg"] > 1 and bad["status"] == "outside_unit_interval"
    conflict = rg.inference(np.array([-0.5, 0.2, 0.4]), cov)
    assert conflict["joint_low"] is None and conflict["status"] == "empty_joint_set"


def test_shared_probes_scaling_and_pair_order():
    y, x, f, bins, order, excl, _ = synthetic(bins=1)
    Y = np.c_[y**2, y, -y, 3 * y**2 - 0.2 * y]
    args = (x, f, bins, order, excl)
    a = rg.prepare(Y, *args, probes=4096, buffer_mib=4)
    b = rg.prepare(Y * np.array([[3.0, -2.0, -2.0, 0.5]]), *args, probes=4096, buffer_mib=1)
    rows = a.pairs(list(combinations(range(4), 2)))
    assert len(rows) == 6
    r = rows[0]
    s = b.pair(1, 0)
    assert r["c12"] == pytest.approx(-s["c12"])
    assert r["g12"] == pytest.approx(-s["g12"] / 6)
    assert r["se_c12"] == pytest.approx(s["se_c12"], abs=1.0e-7)
    assert r["se_h2_1"] == pytest.approx(s["se_h2_2"], abs=1.0e-7)
    assert r["half_se_c12"] > 0
    exact = rg.prepare(Y, *args, probes=0).pair(0, 1)
    assert r["se_c12"] == pytest.approx(exact["se_c12"], rel=0.025)


def test_cli_all_selected_pairs_and_common_cases(tmp_path):
    y, x, f, bins, order, excl, _ = synthetic(bins=1)
    n = len(y)
    ids = np.array(["id" + str(i) for i in range(n)])

    def write(folder, header, rows):
        with (tmp_path / folder).open("w") as h:
            c = csv.writer(h, delimiter="\t")
            c.writerow(header.split())
            c.writerows(rows)

    spec = dict(
        format="snipar-snp-grm-v1",
        pedigree="ped",
        excluded_families="ex",
        bins=[dict(name="test", markers=70, K="k.npy", Q="q.npy")],
    )
    _, k, q = bins[0]
    np.save(tmp_path / "k.npy", k[np.ix_(order, order)])
    np.save(tmp_path / "q.npy", q[np.ix_(order, order)])
    for key, v in [("ids", ids), ("families", f), ("blocks", f)]:
        np.save(tmp_path / key, v)
        spec[key] = key + ".npy"
    (tmp_path / "manifest.json").write_text(json.dumps(spec))
    write(
        "ped",
        "family_id child_id mother_id father_id block_id",
        ((b, i, "0", "0", b) for b, i in zip(f, ids)),
    )
    write("ex", "family1 family2", [])
    write(
        "ph",
        "id A B C D sex",
        ((i, z, z * z, w, "NA" if j < 8 else z + w, v) for j, (i, z, (v, w)) in enumerate(zip(ids, y, x))),
    )
    args = [
        "snp-rg",
        "--matrices",
        str(tmp_path),
        "--phenotypes",
        str(tmp_path / "ph"),
        "--covariates",
        "sex",
        "--trace-probes",
        "0",
    ]

    def go(name, extra):
        dest = tmp_path / name
        main(args + extra + ["--out", str(dest)])
        with (dest / "correlations.tsv").open() as h:
            rows = list(csv.DictReader(h, delimiter="\t"))
        return rows, json.loads((dest / "qc.json").read_text())

    allp, info = go("all", [])
    assert len(allp) == 6 and len(info["rosters"]) == 2
    assert [r["n"] for r in info["rosters"]] == [n, n - 8]
    short, info = go("short", ["--traits", "B", "C", "A"])
    assert len(short) == 3 and len(info["rosters"]) == 1
    assert float(short[1]["c12"]) == pytest.approx(float(allp[0]["c12"]))
    write("pairs", "trait1 trait2", [("A", "D"), ("C", "B")])
    selected, info = go("list", ["--pairs", str(tmp_path / "pairs")])
    assert [r["trait1"] for r in selected] == ["A", "C"]
    complete, info = go("complete", ["--complete-cases"])
    assert len(complete) == 6 and len(info["rosters"]) == 1 and int(complete[0]["n"]) == n - 8
    with pytest.raises(FileExistsError):
        go("all", [])
    again = ["--checkpoint-dir", str(tmp_path / "scratch")]
    assert go("try1", again) == go("try2", again)
    with pytest.raises(ValueError, match="separate"):
        go("tmp", ["--checkpoint-dir", str(tmp_path / "tmp")])
    with pytest.raises(ValueError, match="changed"):
        go("bad", again + ["--traits", "A", "B"])


def test_missing_and_bad_inputs():
    with pytest.raises(ValueError, match="appear once"):
        cli.selection(["id", "A", "B"], [], pairs=[("A", "B"), ("B", "A")])
    with pytest.raises(ValueError, match="duplicate"):
        cli.selection(["id", "A", "A"], [])
    with pytest.raises(ValueError, match="at least two"):
        cli.selection(["id", "A", "B"], ["A"])
    y, x, f, bins, order, excl, _ = synthetic(bins=1)
    args = (np.c_[y, y**2, np.ones(len(y))], x, f, bins, order, excl, ["a", "b", "c"], [(0, 1), (0, 2)])
    rows, qc = next(cli.batch(*args, probes=0))
    assert len(rows) == 1 and qc["omitted"][0]["trait2"] == "c"
    with pytest.raises(ValueError, match="constant"):
        next(cli.batch(*args, strict=True))
    with pytest.raises(ValueError, match="16 trace probes"):
        rg.prepare(args[0][:, :2], *args[1:6], probes=1)
    with pytest.raises(ValueError, match="no covariate"):
        rg.prepare(*args[:6])


def test_matched_reduced_marker_and_ibd_scores():
    y, x, f, bins, order, excl, ibd = synthetic(bins=1)
    args = (np.c_[y, y * y], x, f, bins, order, excl)
    a = rg.prepare(*args, probes=0)
    b = rg.prepare(*args, probes=0, ibd=ibd, target="marker_only")
    c = rg.prepare(*args, probes=0, ibd=ibd, target="ibd_only")
    np.testing.assert_allclose(a.genetic, b.genetic, atol=1.0e-9)
    np.testing.assert_allclose(np.array(b.qc["response"])[1:], [1.0, 0.0, 0.0], atol=1.0e-8)
    np.testing.assert_allclose(np.array(c.qc["response"])[[0, 2, 3]], [1.0, 0.0, 0.0], atol=1.0e-8)
    total = rg.prepare(*args, probes=0, ibd=ibd, target="total")
    np.testing.assert_allclose(total.qc["response"], [1.0, 1.0, 0.0, 0.0], atol=1.0e-8)
    with pytest.raises(ValueError, match="require"):
        rg.prepare(*args, probes=0, target="ibd_only")


def test_local_restart_and_fingerprints(tmp_path, monkeypatch):
    # These artificial files include no roster IDs in the stored records.
    import argparse
    from snipar.rdr_rg_resume import signature, Checkpoints

    entries = ("ids", "families", "blocks", "pedigree", "excluded_families")
    metadata = {name: name for name in entries}
    metadata["bins"] = [{"K": "k", "Q": "q"}]
    for name in [*entries, "k", "q", "ph", "manifest.json"]:
        (tmp_path / name).write_bytes(b"cohort-A")
    args = argparse.Namespace(
        phenotypes=tmp_path / "ph",
        design=None,
        pairs=None,
        traits=["a", "b", "c"],
        covariates=[],
        target="snp_sum",
        seed=42,
        trace_probes=0,
        complete_cases=False,
        between_only=False,
        distance_covariates=[],
        variance_covariates=[],
        strict=False,
    )
    sig = signature(args, tmp_path, metadata)
    root = tmp_path / "local"
    ck = Checkpoints(root, sig)
    y, x, f, bins, order, excl, _ = synthetic(bins=1)
    y3 = np.c_[y, y * y, x[:, 0]].copy()
    y3[:4, 2] = np.nan
    data = (y3, x[:, 1:], f, bins, order, excl, args.traits, [(0, 1), (0, 2), (1, 2)])
    # Fresh fits record the available-memory policy in the QC dictionary.
    # Pin both scratch sizes so a change in host load cannot invalidate
    # the exact round-trip comparison of records and all QC fields.
    options = dict(probes=0, tile_mib=16, buffer_mib=16)
    normal = list(cli.batch(*data, **options))
    assert len(normal) == 2
    pending = cli.batch(*data, checkpoints=ck, **options)
    assert next(pending) == normal[0]
    pending.close()
    count = []
    original = rg.prepare

    def run(*args, **kwargs):
        count.append(len(args[0]))
        return original(*args, **kwargs)

    monkeypatch.setattr(rg, "prepare", run)
    resumed = list(cli.batch(*data, checkpoints=Checkpoints(root, sig), **options))
    assert normal == resumed and count == [len(y) - 4]
    assert list(cli.batch(*data, checkpoints=ck, **options)) == normal
    assert count == [len(y) - 4]
    args.tile_mib = 16
    assert signature(args, tmp_path, metadata) == sig
    args.seed += 1
    assert signature(args, tmp_path, metadata) != sig
    args.seed -= 1
    (tmp_path / "q").write_bytes(b"cohort-B")
    changed = signature(args, tmp_path, metadata)
    assert changed != sig
    with pytest.raises(ValueError, match="changed"):
        Checkpoints(root, changed)
    ck.path(1).write_text("broken")
    with pytest.raises(ValueError, match="Invalid checkpoint"):
        list(cli.batch(*data, probes=0, checkpoints=ck))


def test_checkpoint_omitted_rows(tmp_path):
    from snipar.rdr_rg_resume import Checkpoints

    y, x, f, bins, order, excl, _ = synthetic(bins=1)
    ck = Checkpoints(tmp_path, "abc")
    args = (np.c_[y, np.ones(len(y))], x, f, bins, order, excl, ["a", "b"], [(0, 1)])
    res = list(cli.batch(*args, probes=0, checkpoints=ck))
    assert res[0][0] == [] and res == list(cli.batch(*args, probes=0, checkpoints=ck))
