"""The resource-saving GRM is exactly the measured principal submatrix."""
import numpy as np
import pytest
from scipy import sparse

from snipar.rdr_grm_stream import RowSpool, symmetric
from snipar.rdr_reml_grm import load


def test_spooled_upper_and_lower(tmp_path):
    rng = np.random.default_rng(27)
    n = 1456
    d = 1 + rng.random(n) / 12
    pairs = rng.integers(0, n - 3, (93082, 2))
    i, j = np.unique(np.sort(pairs[pairs[:, 0] != pairs[:, 1]]), axis=0).T
    pick = rng.permutation(len(i))
    i, j = i[pick], j[pick]
    x = rng.random(len(i))
    spool = RowSpool(tmp_path, n, 1)
    assert spool.rows < n and spool.batch < len(i)
    for row in zip(i, j, x):
        spool.append(*row)
    output = tmp_path / "kin.npz"
    ids = np.arange(n).astype(str)
    spool.save(output, d, dict(ids=ids))
    k, keys = load(output)
    a = sparse.csr_matrix((x, (i, j)), shape=(n, n))
    expected = a + a.T + sparse.diags(d)
    np.testing.assert_array_equal(ids, keys)
    assert k.has_canonical_format and (k != expected).nnz == 0
    assert symmetric(k.indptr, k.indices, k.data, 1.0e-8)
    assert not symmetric(a.indptr, a.indices, a.data, 1.0e-8)
    lower = a.T.tocsr()
    assert not symmetric(lower.indptr, lower.indices, lower.data, 1.0e-8)


def test_empty_and_duplicate_partitions(tmp_path):
    with pytest.raises(ValueError, match="at least"):
        RowSpool(tmp_path, 10**5, 1)
    spool = RowSpool(tmp_path, 5, 1)
    with pytest.raises(ValueError, match="ordered"):
        spool.append(2, 1, 0.4)
    spool.append(1, 2, 0.1)
    spool.append(1, 2, 0.1)
    with pytest.raises(ValueError, match="duplicate"):
        spool.assemble(np.ones(5))
    other = tmp_path / "none"
    other.mkdir()
    spool = RowSpool(other, 260, 1)
    spool.save(other / "d.npz", np.ones(260), dict(ids=np.arange(260)))
    d, _ = load(other / "d.npz")
    np.testing.assert_array_equal(d.toarray(), np.eye(260))


@pytest.mark.parametrize("dtype", [np.int32, np.int64])
def test_sorted_comparison(dtype):
    rng = np.random.default_rng(131)
    for _ in range(20):
        a = np.triu(rng.choice([0.0, 0.25, 1.0e-10], (22, 22)), 1)
        b = a + a.T + np.eye(22)
        b[rng.integers(22), rng.integers(22)] += rng.choice([1.0e-10, 0.1])
        b[rng.integers(22), rng.integers(22)] = 0.0
        k = sparse.csr_matrix(b)
        assert symmetric(k.indptr.astype(dtype), k.indices.astype(dtype), k.data, 1.0e-8) == (
            np.max(np.abs(b - b.T)) <= 1.0e-8
        )
