"""The component graph is common to R, B and C. The mean remains global."""
import numpy as np
import pytest
from scipy import sparse

from snipar import resources
from snipar.rdr_power.trio_design import TrioDesign


def full(op):
    a = op.matrix.toarray()
    if op.basis is not None:
        a += op.basis @ op.correction @ op.basis.T
    return a


def data():
    rng = np.random.default_rng(190)
    sizes = [5, 7, 7, 9] * 8
    n = sum(sizes)
    ids = np.array([str(i) for i in range(n + 5)])
    trio = {"ids": ids[:n]}
    for name in ("R", "B", "C"):
        pieces = []
        for d in sizes:
            a = rng.normal(size=(d, 2 * d))
            pieces.append(sparse.csr_matrix(a @ a.T / (2 * d)))
        trio[name] = sparse.block_diag(pieces, format="csr")
    out = rng.permutation(len(ids))
    select = np.arange(n)
    return trio, select, ids[out], rng.normal(size=n + 5)


@pytest.mark.parametrize("remove", [False, True])
def test_block_pilot_and_converged_global_fixed_effects(remove):
    trio, select, ids, y = data()
    if remove:
        select = select[select % 17 != 3]
    x = np.column_stack([np.ones(len(ids)), np.cos(np.arange(len(ids)))])
    theta = [.4, .0, .0, .6]
    block = TrioDesign.prepare(trio, select, ids, converged=True)
    dense = TrioDesign.prepare(trio, select, ids, solver="dense", converged=True)
    assert block.diagnostics["used"] == "disconnected_blocks"
    assert block.diagnostics["largest_block"] == 9
    assert block.diagnostics["working_matrix_entries"] < len(ids)**2 / 10
    np.testing.assert_allclose(full(block.pilot(ids, theta)), full(dense.pilot(ids, theta)), atol=1e-10)
    got = block.fit(ids, x, y, theta, return_kernel=True)
    ref = dense.fit(ids, x, y, theta, return_kernel=True)
    np.testing.assert_allclose(full(got["kernel"]), full(ref["kernel"]), atol=1e-10)
    np.testing.assert_allclose(full(got["kernel"]) @ x, 0, atol=1e-10)
    np.testing.assert_allclose(list(got["coefficients"].values()), list(ref["coefficients"].values()),
                               atol=1e-8)


def test_no_cancellation_and_memory_preflight(monkeypatch):
    trio, select, ids, _ = data()
    d = len(select)
    path = sparse.diags([np.ones(d - 1), np.ones(d - 1)], [-1, 1], shape=(d, d))
    trio["C"] += path
    trio["B"] -= path
    assert TrioDesign.prepare(trio, select, ids).diagnostics["used"] == "dense"
    monkeypatch.setattr(resources, "get_memory_budget", lambda: 512)
    with pytest.raises(MemoryError, match="Complete-trio covariance"):
        TrioDesign.prepare(trio, select, ids)
