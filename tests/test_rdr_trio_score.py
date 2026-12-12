"""The extra complete-trio regression must be safe before combining."""
import numpy as np
import pytest
from snipar.rdr_power.trio_score import adjusted_score, blocked_pairs


def test_between_exclusions_include_unmeasured_family_members():
    rows = [(0,0,100,200),(1,1,100,200),(2,2,100,300),(3,3,2,400),
            (4,4,101,201),(5,5,101,201),(6,6,102,202)]
    # Direct-line ancestor 0 -> 4 blocks siblings on both ends.
    pairs = blocked_pairs(rows, {0:{4}})
    assert set(pairs) == {(0,2),(1,2),(2,3),(0,4),(1,4),(0,5),(1,5)}


def sample():
    rng=np.random.default_rng(123)
    ids=np.array([f"id_{j}" for j in range(19)])
    home=np.repeat(np.arange(10),2)[:len(ids)]
    M=rng.normal(size=(10,48))[home]
    G=M+rng.normal(size=M.shape)
    B=M@M.T
    C=G@M.T+M@G.T
    R=G@G.T
    s=rng.permutation(14)
    trios={k:mat[np.ix_(s,s)] for k,mat in [('R',R),('B',B),('C',C)]}
    trios.update(ids=ids[s],excluded=[(1,5)],between_excluded=[(0,7),(3,9)])
    return trios,ids,home


@pytest.mark.parametrize("batch",[1,3,128])
def test_adjusted_kernel_matches_full_design_and_nuisance_projections(batch):
    trio,ids,fam=sample()
    keep=np.arange(len(ids))!=11
    ids,fam=ids[keep],fam[keep]
    q,report=adjusted_score(trio,ids,fam,8,batch=batch)
    assert report["used"]
    pos={v:i for i,v in enumerate(ids)}
    where=np.array([pos.get(v,-1) for v in trio["ids"]])
    i,j=np.triu_indices(len(where),1)
    good=(where[i]>=0)&(where[j]>=0)&(fam[where[i]]!=fam[where[j]])
    for a,b in [*trio["excluded"],*trio["between_excluded"]]:
        good&=~((i==a)&(j==b))
    i,j=i[good],j[good]
    assert report["pairs"]==len(i)
    # A direct regression on all four columns, including zero sharing.
    X=np.stack([trio[k][i,j] for k in ("R","B","C")]+[np.ones(len(i))],axis=1)
    Z=q.matrix.toarray()+q.basis@q.correction@q.basis.T
    values=2*Z[where[i],where[j]]
    np.testing.assert_allclose(values@X,[1,0,0,0],atol=1.e-11)
    np.testing.assert_allclose(values,np.linalg.pinv(X)[0],atol=1.e-11)
    Z[where[i],where[j]]=Z[where[j],where[i]]=0.
    np.testing.assert_allclose(Z,0.,atol=1.e-14)
    y=np.random.default_rng(1234).normal(size=len(ids))
    np.testing.assert_allclose(q.values(y),np.linalg.lstsq(X,y[where[i]]*y[where[j]],rcond=None)[0][0],atol=1.e-12)
    trio["R"]=trio["R"]+3.5*trio["B"]-2*trio["C"]+10
    other,_=adjusted_score(trio,ids,fam,8,batch=batch)
    np.testing.assert_allclose(q.values(y),other.values(y),atol=1.e-12)


def test_omit_when_two_supports_duplicate_or_design_degenerate():
    trio,ids,home=sample()
    for fam,count in [(home,7),(np.arange(len(home)),3),(home,0)]:
        score,report=adjusted_score(trio,ids,fam,count)
        assert score is None and report["reason"]
    trio["R"]=trio["C"]-trio["B"]
    score,report=adjusted_score(trio,ids,home,9)
    assert score is None and "no independent" in report["reason"]
    trio["between_excluded"]=None
    score,report=adjusted_score(trio,ids,home,9)
    assert score is None and "legacy" in report["reason"]


def test_sparse_csr_trio_regression_matches_dense_and_rejects_inf_outcome(tmp_path):
    from scipy import sparse
    from snipar.rdr_reml_design import read_outcome

    trio_dense, ids, fam = sample()
    trio_sparse = {
        **trio_dense,
        "R": sparse.csr_matrix(trio_dense["R"]),
        "B": sparse.csr_matrix(trio_dense["B"]),
        "C": sparse.csr_matrix(trio_dense["C"]),
    }
    q_dense, rep_dense = adjusted_score(trio_dense, ids, fam, 9)
    q_sparse, rep_sparse = adjusted_score(trio_sparse, ids, fam, 9)
    assert rep_dense["pairs"] == rep_sparse["pairs"]
    np.testing.assert_allclose(rep_dense["coefficients"], rep_sparse["coefficients"], rtol=1e-12, atol=1e-13)
    y = np.random.default_rng(77).normal(size=len(ids))
    np.testing.assert_allclose(q_dense.values(y), q_sparse.values(y), rtol=1e-12, atol=1e-13)

    bad_pheno = tmp_path / "bad.tsv"
    bad_pheno.write_text("id\ty\tx\nid_0\tInf\t1.0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="finite"):
        read_outcome(bad_pheno, "y", ["x"])


def test_sparse_trio_duplicates_zeros_and_deletions():
    """Use an independent dense regression, including all zero-sharing pairs."""
    from scipy import sparse
    from snipar.rdr_power.trio_score import sparse_trio_regression

    rng = np.random.default_rng(2106)
    n = 19
    m = 14
    selection = rng.permutation(n)[:m]
    loc = rng.permutation(n + 1)[:m]
    codes = np.array([2, 6, 3*m+7, 4*m+9, 9*m+11])
    i, j = np.triu_indices(m, 1)
    keep = ~np.isin(i*m + j, codes)
    i, j = i[keep], j[keep]
    trio, values = {}, []
    for key in ("R","B","C"):
        g = np.triu(rng.normal(size=(n, n)) * (rng.random((n, n)) < 0.25), 1)
        dense = g + g.T
        values.append(dense[selection[i], selection[j]])
        mat = sparse.csr_matrix(dense)
        if key == "R":
            # A valid noncanonical representation from additive contributions.
            mat = sparse.csr_matrix((np.repeat(mat.data/2, 2), np.repeat(mat.indices, 2),
                                     mat.indptr*2), shape=mat.shape)
        for part in (mat.data, mat.indices, mat.indptr):
            part.setflags(write=False)
        trio[key] = mat
    r, b, c = values
    assert np.any((r == 0) & (b == 0) & (c == 0))
    x = np.column_stack((np.ones(len(i)), b, c))
    residual = r - x @ np.linalg.lstsq(x, r, rcond=None)[0]
    ss = residual @ residual
    expected = np.zeros((n+1, n+1))
    expected[loc[i], loc[j]] = residual / (2*ss)
    score, info = sparse_trio_regression(trio, selection, loc, n+1, codes)
    operator = score.matrix.toarray() + score.basis @ score.correction @ score.basis.T
    assert info["pairs"] == len(i)
    np.testing.assert_allclose(info["sum_squares"], ss)
    np.testing.assert_allclose(operator, expected + expected.T, atol=1e-12)
    assert not trio["R"].has_canonical_format
