"""Against direct projected traces, including tiny slabs and one-marker-class fits."""
import numpy as np
import pytest
from scipy import sparse
from scipy.optimize import nnls

from snipar import rdr_snp_fit as fit


def synthetic(seed=1882, singleton=False, bins=3):
    rng = np.random.default_rng(seed)
    size = np.ones(46, dtype=int) if singleton else np.tile([1, 2, 3, 4, 2], 5)
    n = size.sum()
    all_rows = n + 13
    family = np.repeat([f"S{i}" for i in range(len(size))], size)[rng.permutation(n)]
    order = rng.permutation(all_rows)[:n]
    panel = []
    for i in range(bins):
        x = rng.normal(size=(all_rows, 70))
        z = x + 0.25 * rng.normal(size=x.shape)
        panel.append(
            (
                str(i),
                np.asfortranarray(x @ x.T / 70, np.float32),
                np.asfortranarray(z @ z.T / 70, np.float32),
            )
        )
    kin = rng.normal(size=(n, 80))
    kin = kin @ kin.T / 80
    anchor = kin.copy()
    np.fill_diagonal(anchor, 0.0)
    excl = [("S1", "S4"), ("S4", "S1"), ("S0", "S19")]
    return (
        rng.normal(size=n),
        rng.normal(size=(n, 2)),
        family,
        panel,
        order,
        excl,
        (sparse.csr_matrix(kin), anchor),
    )


@pytest.mark.parametrize("joint", [True, False])
@pytest.mark.parametrize("between", [True, False])
@pytest.mark.parametrize("singleton", [True, False])
def test_unequal_family_sizes_and_mask(joint, between, singleton, tmp_path):
    y, x, f, bins, order, excl, ibd = synthetic(singleton=singleton)
    args = (y, x, f, bins, order, excl, tmp_path, ("1", "2"), ibd if joint else None, between)
    opts = dict(fitted_se=(["0"], 64, 77), fitted_total=joint)
    h1, q1 = fit.estimate(*args, **opts, tile_bytes=8 * len(y) * 24 * 5)
    assert not list(tmp_path.iterdir())
    assert q1["tiles"] > 1
    assert q1["excluded_distinct_family_pairs"] == 2
    h0, q0 = fit.estimate(*args, **opts)
    np.testing.assert_allclose(list(h1.values()), list(h0.values()), atol=3.0e-9, rtol=3.0e-9)
    for key in ("response", "working_gram", "numerators"):
        np.testing.assert_allclose(q1[key], q0[key], atol=5.0e-9, rtol=5.0e-9)
    for key in ("covariance", "correlation"):
        np.testing.assert_allclose(
            q1["fitted_component_se"][key], q0["fitted_component_se"][key], rtol=3.0e-9, atol=3.0e-9
        )
    if joint:
        c = q1["fitted_component_se"]
        rows = c["rows"]
        assert [r["parameter"] for r in rows] == [
            "rare_snp",
            "common_snp",
            "total",
            "residual_ibd",
            "snp_sum",
        ]
        cov = np.array(c["covariance"])
        np.testing.assert_allclose(cov[:, 0] + cov[:, 1] + cov[:, 3], cov[:, 2])
        np.testing.assert_allclose(cov[:, 0] + cov[:, 1], cov[:, 4])


@pytest.mark.parametrize("joint", [True, False])
@pytest.mark.parametrize("vary", [False, True])
def test_array_phenotype_fit_explicit(tmp_path, joint, vary):
    y, x, f, bins, order, excl, ibd = synthetic(bins=1)
    if vary:
        x[:, 1] = np.array([int(s[1:]) % 4 for s in f]) * 0.5 - 1.0
    n = len(y)
    h, q = fit.estimate(
        y,
        x,
        f,
        bins,
        order,
        excl,
        tmp_path,
        ("0",),
        ibd if joint else None,
        fitted_se=([], 64, 23),
        tile_bytes=8 * n * 18 * 5,
        fitted_total=joint,
        covariance_fit="phenotype",
        variance_columns=(1,) if vary else (),
    )
    row = q["fitted_component_se"]
    assert row["fit"] == "phenotype" and row["trace"] == "exact"
    assert row["parameters"] == (["common_snp", "total", "residual_ibd"] if joint else ["common_snp"])
    design = np.column_stack([np.ones(n), x])
    P = np.eye(n) - design @ np.linalg.pinv(design)
    J = (f[:, None] == f[None, :]).astype(float)
    V = 0.8 * np.eye(n) + 0.2 * J
    precision = np.linalg.inv(V)
    chip = bins[0][1][np.ix_(order, order)].astype(float)
    q_raw = bins[0][2][np.ix_(order, order)].astype(float)
    q_raw[J > 0] = 0.0
    for a, b in excl:
        q_raw[np.ix_(f == a, f == b)] = 0.0
        q_raw[np.ix_(f == b, f == a)] = 0.0
    i, j = np.where(np.triu(J, 1))
    dx = np.eye(n)[i] - np.eye(n)[j]
    dist = np.diag(dx @ chip @ dx.T) / 2
    scores = [
        precision @ q_raw @ precision,
        dx.T @ np.diag((dist - dist.mean()) / 2) @ dx,
        precision,
        precision @ J,
    ]
    kk = [chip]
    if joint:
        scores.insert(0, ibd[1])
        kk.insert(0, ibd[0].toarray())
    kk = [b / (b.trace() / n - b.mean()) for b in kk]
    if vary:
        E = np.diag((x[:, 1] + 1.0) / 1.5)
        scores.append(E)
        kk += [np.eye(n) - E, J, E]
    else:
        kk += [np.eye(n), J]
    scores = [P @ b @ P for b in scores]
    np.testing.assert_allclose(q["response"], [[np.sum(b * k) for k in kk] for b in scores], atol=1.0e-8)
    if vary:
        # Genetic coefficients have zero sensitivity to any linear
        # combination of the two background-specific residual kernels.
        for col in (-3, -1):
            system = np.asarray(q["response"])
            coefficients = fit.solve_gmm(np.asarray(q["working_gram"]), system, system[:, col])[0]
            np.testing.assert_allclose(coefficients[: len(kk) - 3], 0.0, atol=1.0e-10)
    B = np.column_stack([(P @ v @ P).ravel() for v in kk])
    e = P @ y
    t = nnls(B, np.outer(e, e).ravel() / np.mean(e * e))[0]
    np.testing.assert_allclose(list(row["coefficients"].values()), t, atol=3.0e-9)
    w = np.asarray(q["working_gram"])
    d = np.asarray(q["response"])
    L = np.linalg.solve(d.T @ np.linalg.solve(w, d), np.linalg.solve(w, d).T)
    C = sum(a * b for a, b in zip(t, kk))
    groups = [[1], [0, 1], [0]] if joint else [[0]]
    ops = [
        sum(a * b for a, b in zip(L[z].sum(axis=0), scores)) - r["h2"] * P / n
        for z, r in zip(groups, row["rows"])
    ]
    expected = [[2 * np.trace(a @ C @ b @ C) for b in ops] for a in ops]
    np.testing.assert_allclose(row["covariance"], expected, atol=3.0e-9)
    # Compare residualization on the extra equation to a direct constrained
    # minimum-variance system, including the random phenotype denominator.
    _, rq = fit.estimate(
        y,
        x,
        f,
        bins,
        order,
        excl,
        tmp_path,
        ("0",),
        ibd if joint else None,
        fitted_se=([], 64, 23),
        tile_bytes=8 * n * 18 * 5,
        fitted_total=joint,
        covariance_fit="phenotype",
        variance_columns=(1,) if vary else (),
        reweight=True,
    )
    details = rq["fitted_component_se"]
    np.testing.assert_allclose(details["covariance"], expected, atol=3.0e-9)
    metric = np.array([[2 * np.trace(a @ C @ b @ C) for b in scores] for a in scores])
    ls = fit.solve_gmm(metric, d, np.eye(len(d)))[0]
    a0 = (
        np.array(
            [
                0.8 if k == "individual_residual" else 0.2 if k == "sibship" else 0.0
                for k in q["score_names"]
            ]
        )
        / n
    )
    custom = details["reweighting"]
    assert custom["extra_directions"] == 1
    for i, r in enumerate(custom["rows"]):
        target = np.eye(len(d.T))[groups[i]].sum(0)
        w = (target - r["standard_h2"] * (a0 @ d)) @ ls + r["standard_h2"] * a0
        np.testing.assert_allclose(w @ d, target, atol=1.0e-8)
        np.testing.assert_allclose(
            w - L[groups[i]].sum(0), custom["additional_score_weights"][i], atol=3.0e-9
        )
        value = w @ np.array(q["numerators"]) / q["vp"]
        np.testing.assert_allclose(value, r["weighted_h2"], atol=3.0e-9)
        v = w - value * a0
        np.testing.assert_allclose(np.sqrt(v @ metric @ v), r["fitted_se"], atol=3.0e-9)
        assert r["pilot_precision_ratio"] >= 1.0 - 1.0e-9


def test_distance_slope_orthogonal_to_group_variance(tmp_path):
    y, x, f, bins, order, excl, _ = synthetic(bins=1)
    x[:, 1] = np.array([int(s[1:]) % 3 for s in f])
    # Other covariates varying within families can produce low-rank projection
    # terms. Use only the family-constant column for this exact null test.
    from snipar.rdr_snp_stream import SlabFit

    model = SlabFit(y, x[:, 1:], f, bins, order, excl, None, False, 1024**2, (0,))
    a = model.blocks[1].toarray()
    sx = x[model.sort, 1]
    np.testing.assert_allclose(np.trace(a @ np.diag(2 + sx)), 0.0, atol=1.0e-12)
    h, q = fit.estimate(y, x, f, bins, order, excl, tmp_path, distance_columns=(1,))
    assert q["distance_adjustment_rank"] == 2
    with pytest.raises(ValueError, match="constant"):
        fit.estimate(y, x, f, bins, order, excl, tmp_path, distance_columns=(0,))
    with pytest.raises(ValueError, match="largest"):
        fit.estimate(y, x, f, bins, order, excl, tmp_path, tile_bytes=1)
    bins[0][2][order[3], order[7]] += 2.0
    with pytest.raises(ValueError, match="Asymmetric"):
        fit.estimate(y, x, f, bins, order, excl, tmp_path, tile_bytes=1024**2)


@pytest.mark.parametrize("tiles", [0, 71680])
@pytest.mark.parametrize("which", [1, 3])
def test_paired_snp_reuses_exact_full_equations(tmp_path, tiles, which):
    y, x, f, bins, order, excl, ibd = synthetic(bins=which)
    args = (y, x, f, bins, order, excl, tmp_path, ["0"])
    short, q0 = fit.estimate(*args, tile_bytes=tiles)
    h, q = fit.estimate(
        *args,
        ibd,
        also_snp_only=True,
        tile_bytes=tiles,
        fitted_se=([] if which == 1 else ["1", "2"], 64, 83),
        fitted_total=True,
    )
    for b, _, _ in bins:
        assert h["snp_only:" + b] == pytest.approx(short["snp:" + b])
    assert h["snp_only_common"] == pytest.approx(short["common_snp"])
    assert h["snp_only"] == pytest.approx(short["snp_sum"])
    w0 = fit.working_statistics(short, q0, ["0"])[1]
    w = fit.working_statistics(h, q, ["0"])[1]
    ix = list(h).index("snp_only")
    assert w[ix, ix] == pytest.approx(w0[list(short).index("snp_sum"), list(short).index("snp_sum")])
    fitted = q["fitted_component_se"]
    cols = fitted["parameters"]
    v = np.asarray(fitted["covariance"])
    total = cols.index("snp_sum" if which > 1 else "common_snp")
    sno = cols.index("snp_only")
    delta = cols.index("conditional_minus_snp_only")
    assert v[delta, delta] == pytest.approx(v[sno, sno] + v[total, total] - 2 * v[total, sno])
    assert fitted["rows"][sno]["h2"] == pytest.approx(short["snp_sum"])
    assert fitted["rows"][delta]["h2"] == pytest.approx(h["snp_sum"] - short["snp_sum"])


@pytest.mark.parametrize("single", [True, False])
@pytest.mark.parametrize("between", [False, True])
def test_residual_background_and_reduced_equations(tmp_path, single, between):
    y, x, f, bins, order, excl, ibd = synthetic(singleton=single, bins=2)
    v = np.array([int(s[1:]) % 4 for s in f])
    opts = dict(variance_columns=(0, 1), between_only=between, fitted_se=(["1"], 32, 29))
    x = np.stack([v, v**2], axis=1)
    a = (y, x, f, bins, order, excl, tmp_path, ["0"])
    h0, z0 = fit.estimate(*a, **opts)
    h, z = fit.estimate(*a, ibd=ibd, also_snp_only=True, fitted_total=True, **opts)
    assert h["snp_only"] == pytest.approx(h0["snp_sum"])
    assert np.isfinite(z["fitted_component_se"]["covariance"]).all()
    assert z["variance_basis"]["columns"] == [0, 1]
    assert z["variance_basis"]["divisor"] == pytest.approx(2.0)
    # The CLI must reject the collinearity in the mean first.
    with pytest.raises(ValueError, match="Unidentified fixed effects"):
        fit.estimate(y, np.stack([v, 1 - v], 1), *a[2:], **opts)
    from snipar.rdr_snp_stream import variance_basis

    with pytest.raises(ValueError, match="dependent"):
        variance_basis(np.stack([v, 1 - v], 1), ([], []), (0, 1))
    if not single:
        x[0::2, 0] += np.arange(len(x[0::2]))
        with pytest.raises(ValueError, match="within each"):
            fit.estimate(*a, **opts)


@pytest.mark.parametrize("between_only", [True, False])
def test_numerical_precision_invariant_to_slab_budget(tmp_path, monkeypatch, between_only):
    from snipar import rdr_snp_uncertainty

    monkeypatch.setattr(rdr_snp_uncertainty, "EXACT_LIMIT", 1)
    y, x, f, bins, order, excl, ibd = synthetic(bins=2)

    def solve(limit):
        return fit.estimate(
            y,
            x,
            f,
            bins,
            order,
            excl,
            tmp_path,
            ("1",),
            ibd,
            fitted_se=(["0"], 256, 823),
            fitted_total=True,
            between_only=between_only,
            covariance_fit="phenotype",
            reweight=True,
            probe_buffer_mib=limit,
        )[1]["fitted_component_se"]

    split = solve(1)
    full = solve(64)
    assert split["probe_batch"] < full["probe_batch"]
    np.testing.assert_allclose(split["covariance"], full["covariance"], atol=1.0e-10)
    if between_only:
        assert not split["reweighting"]["rows"]
        assert split["reweighting"]["status"] == "exactly_identified"
    else:
        assert split["reweighting"]["extra_directions"] == 2
        assert len(split["reweighting"]["rows"]) == 5
        np.testing.assert_allclose(
            split["reweighting"]["covariance"], full["reweighting"]["covariance"], atol=1.0e-10
        )


def test_weighted_total_components_and_paired_change(tmp_path):
    y, x, f, bins, order, excl, ibd = synthetic(bins=2)
    _, q = fit.estimate(
        y,
        x,
        f,
        bins,
        order,
        excl,
        tmp_path,
        ("1",),
        ibd,
        fitted_se=(["0"], 256, 823),
        fitted_total=True,
        also_snp_only=True,
        covariance_fit="phenotype",
        reweight=True,
    )
    standard = q["fitted_component_se"]
    alt = standard["reweighting"]
    names = standard["parameters"]
    assert names == alt["parameters"]
    h = np.array([b["weighted_h2"] for b in alt["rows"]])
    original = np.array([b["h2"] for b in standard["rows"]])
    cov = np.asarray(alt["covariance"])
    both = np.asarray(alt["standard_weighted_covariance"])
    np.testing.assert_allclose(both[: len(h), : len(h)], standard["covariance"], atol=1.0e-12)
    np.testing.assert_allclose(both[len(h) :, len(h) :], cov, atol=1.0e-12)
    for i, nm in enumerate(names):
        r = alt["rows"][i]
        np.testing.assert_allclose(
            r["paired_se"] ** 2, both[i, i] + cov[i, i] - 2 * both[i, i + len(h)], atol=1.0e-12
        )
        if nm.startswith("snp_only"):
            assert original[i] == h[i]
            assert r["paired_se"] == 0
    for name, left, right in [
        ("total", "residual_ibd", "snp_sum"),
        ("snp_sum", "rare_snp", "common_snp"),
        ("snp_sum", "conditional_minus_snp_only", "snp_only"),
    ]:
        i, j, k = map(names.index, (name, left, right))
        np.testing.assert_allclose(h[i], h[j] + h[k], atol=1.0e-11)
        np.testing.assert_allclose(cov[i], cov[j] + cov[k], atol=1.0e-11)


def test_roster_view_uses_original_ibd_in_each_order(tmp_path):
    from snipar.rdr_snp_ibd import _RosterView
    from snipar.rdr_snp_rhe_cov import _apply

    y, x, f, bins, order, excl, ibd = synthetic(bins=2)
    n = len(y)
    idx = np.random.default_rng(329).permutation(n + 7)[:n]
    # Keep seven unmeasured, genotyped participants in the external matrix.
    from scipy import sparse

    rr, cc = ibd[0].nonzero()
    raw = sparse.csr_matrix((ibd[0].data, (idx[rr], idx[cc])), shape=(n + 7, n + 7))
    view = _RosterView(raw, idx)
    assert view.source is raw
    np.testing.assert_allclose(view[np.arange(n), np.arange(n)], ibd[0].diagonal())
    flip = np.arange(n)[::-1]
    np.testing.assert_allclose(_apply(view, flip, x), ibd[0][flip][:, flip] @ x)

    def analyse(kin):
        return fit.estimate(
            y,
            x,
            f,
            bins,
            order,
            excl,
            tmp_path,
            ("1",),
            (kin, ibd[1]),
            tile_bytes=1024**2,
            covariance_fit="phenotype",
            fitted_total=True,
            fitted_se=(["0"], 64, 0),
        )

    old, q = analyse(ibd[0])
    new, r = analyse(view)
    assert old == pytest.approx(new, abs=1.0e-10)
    np.testing.assert_allclose(
        q["fitted_component_se"]["covariance"], r["fitted_component_se"]["covariance"], atol=1.0e-10
    )
