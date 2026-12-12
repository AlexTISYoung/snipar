"""Automatic computation preserves the estimating equations and checks."""
import numpy as np
import pytest
from scipy import sparse

from snipar import resources
from snipar.rdr_power import contrast_plan, lanczos, stream
from test_rdr_lanczos import sample


def test_cost_and_memory_policy():
    choose = contrast_plan.choose
    assert choose(0, 0, 0, budget=0).settings is None
    assert choose(720, 4, 600, budget=2**30).settings is None
    assert choose(1800, 0, 1200, budget=2**30).sparse
    assert choose(1800, 0, 600000, budget=2**30).settings is None
    assert choose(2070, 30, 600000, budget=2**30).settings is None
    normal = choose(6046, 10, 20_000_000, budget=2**32)
    assert normal.settings == lanczos.Settings() and not normal.sparse
    assert choose(6046, 10, 20_000_000, request=None, budget=2**32).settings is None
    limited = choose(1800, 0, 600000, budget=96 * 2**20)
    assert limited.reason == "exact_exceeds_memory" and limited.settings
    with pytest.raises(MemoryError, match="sibling contrasts"):
        choose(1800, 0, 600000, budget=96 * 2**20, request="exact")
    with pytest.raises(MemoryError, match="sibling contrasts"):
        choose(100_000, 0, 1_000_000_000, budget=256 * 2**20)


@pytest.mark.parametrize("bad_depth,bad_probes", [(True, False), (False, True), (True, True)])
def test_adaptive_diagnostics_and_bounded_fallback(monkeypatch, bad_depth, bad_probes):
    monkeypatch.setattr(resources, "get_memory_budget", lambda: 2**30)
    plan = contrast_plan.choose(2048, 2, 500)
    calls = []

    def iterative(cfg):
        calls.append(cfg)
        if len(calls) == 1:
            raise lanczos.DiagnosticError(bad_depth, bad_probes)
        return dict(method="controlled_lanczos", a=0.3)

    result, report = contrast_plan.solve(plan, lambda: pytest.fail("unexpected exact"), iterative)
    assert result["a"] == 0.3 and len(report["failed_checks"]) == 1
    assert calls[1].seed == calls[0].seed
    assert calls[1].probes == (128 if bad_probes else 64)
    assert calls[1].depth == (32 if bad_depth else 16)

    def failure(cfg):
        raise ArithmeticError("invalid bound")

    result, report = contrast_plan.solve(plan, lambda: dict(a=0.32), failure)
    assert report["fallback"] == report["used"] == "exact"
    assert result["a"] == 0.32
    forced = contrast_plan.choose(2048, 2, 500, request=lanczos.Settings())
    with pytest.raises(ArithmeticError, match="invalid bound"):
        contrast_plan.solve(forced, lambda: pytest.fail("forced solver"), failure)
    monkeypatch.setattr(resources, "get_memory_budget", lambda: 2**20)
    with pytest.raises(ArithmeticError, match="Exact fallback"):
        contrast_plan.solve(plan, lambda: pytest.fail("insufficient memory"), failure)


def test_sparse_exact_recovery_and_diagonal(monkeypatch):
    t, x, y, k, i, j, channel, values, den, other = sample(5, n=320, covar=False)
    channels = list(range(1, 7))
    available = [0] + channels
    dense = np.zeros(k.shape)
    ct = t.T.tocsr()
    stream._add_signed(i, j, channel, values, ct.indptr, ct.indices, ct.data, dense)
    parts = lanczos.SparseContrasts(t)
    for h in channels:
        use = channel == h
        parts.add(i[use], j[use], values[use], h)
    expected = stream._contrast_result(t, x, y, dense, k.toarray(), other, channels, available, den)
    saved = k.copy()

    def failure(*args, **kwargs):
        raise ArithmeticError("failure after centering")

    monkeypatch.setattr(lanczos, "_profile", failure)
    with pytest.raises(ArithmeticError, match="centering"):
        lanczos.evaluate(t, x, y, parts, k, other, channels, available, den, lanczos.Settings())
    np.testing.assert_array_equal(k.toarray(), saved.toarray())
    actual = stream._contrast_result(t, x, y, parts, k, other, channels, available, den)
    diagonal = sparse.diags(k.diagonal()).tocsr()
    fast = stream._diagonal_result(t, y, diagonal, other, channels, available)
    reference = stream._contrast_result(t, x, y, dense, diagonal.toarray(), other, channels, available, den)
    for field in ["a", "e", "traces", "trace_self"]:
        np.testing.assert_allclose(actual[field], expected[field], atol=1e-9)
        np.testing.assert_allclose(fast[field], reference[field], atol=1e-9)


def test_default_uses_actual_sparse_kinship_and_matches_joint_inputs(tmp_path):
    """Exercise the selector via the streamed design with signed AND raw entries."""
    import sqlite3
    rng = np.random.default_rng(500)
    d = 1028
    ids = np.arange(2 * d)
    family = ids // 2
    x = np.ones((len(ids), 1))
    # Adjacent sibships have a segment shared between their first children.
    # The two family-average contrasts are +/- 1/2 of that sharing in Q.
    rho = rng.uniform(.37, .63, d)
    si, sj = ids[::2], ids[1::2]
    a = .007
    z = rng.normal(size=d)
    y = np.column_stack([z, -z]).ravel() * np.repeat(np.sqrt((.35 + .65 * (1 - rho)) / 2), 2)
    path = tmp_path / "example.sqlite"
    with sqlite3.connect(path) as db:
        db.execute("CREATE TABLE self_relatedness(person, f)")
        db.executemany("INSERT INTO self_relatedness VALUES(?, 0)", [(int(k),) for k in ids])
        db.execute("CREATE TABLE contrast_extra(i,j,r)")
        db.execute("CREATE TABLE cross_pairs(i,j,channel,q,r)")
        db.executemany("INSERT INTO cross_pairs VALUES(?,?,?,?,?)", [
            (2 * h + u, 2 * h + 2 + v, 1, a * (-1)**(u+v) / 4, a if u == v == 0 else 0.)
            for h in range(d-1) for u in range(2) for v in range(2)
        ])
    meta = dict(cross_pairs=4 * (d-1), contrast_extra_pairs=0, sibling_contrast_cache=1,
                cross_order="block_family_pair")
    edges = dict(stream=path, ids=ids, metadata=meta, sib=np.column_stack([si, sj, rho, rho]))

    def run(mode):
        return stream.reduce(edges, ids, family, x, y, [None] * 11, np.zeros(11), np.zeros(11),
                             si, sj, None, "qr", {}, lanczos=mode)

    fast, reference = run("auto"), run(None)
    decision = fast.diagnostics["contrast_solver"]
    assert decision["used"] == "controlled_lanczos" and decision["storage"] == "csr"
    for field in ("gram", "numerators"):
        np.testing.assert_allclose(getattr(fast, field), getattr(reference, field), atol=1e-9)
    assert abs(fast.contrast["a"] - reference.contrast["a"]) < 0.03 * fast.contrast["curvature_se"]
    np.testing.assert_allclose(fast.contrast["traces"], reference.contrast["traces"], rtol=0.025)
