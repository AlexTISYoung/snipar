"""Exact fixed-effect projection of sibling working covariances for an IBD score bank."""
import numpy as np
from scipy import sparse
from .quadratic import Quadratic


def _apply(score, basis):
    result = score.matrix @ basis
    if score.basis is not None:
        result += score.basis @ (score.correction @ (score.basis.T @ basis))
    return result


def _inner(left, right):
    return np.einsum('ij,ij->', left, right)


def _raw_gram(views):
    """Sparse Frobenius products and the original small-rank score terms."""
    m = len(views)
    out = np.zeros((m, m))
    for i, (a, u, h, v) in enumerate(views):
        for j in range(i + 1):
            b, s, k, t = views[j]
            if i == j and a.has_canonical_format:
                value = a.data @ a.data
            else:
                value = a.multiply(b).sum()
            if k is not None:
                value += _inner(s @ k, a @ t)
            if h is not None:
                value += _inner(u @ h, b @ v)
            if h is not None and k is not None:
                value += _inner(h, (u.T @ s) @ k @ (t.T @ v))
            out[i, j] = out[j, i] = value
    return out


def gram_terms(kernels, family, X=None):
    """Evaluate the I/I, I/FF' and FF'/FF' Gram matrices of all projected scores and VP."""
    f, u = projection(family, X)
    scores = [*kernels, Quadratic(sparse.eye(len(family), format='csr') / len(family))]
    raw = unprojected(scores, f)
    basis = np.column_stack((u, f @ (f.T @ u)))
    return project_gram(raw, f, u, [_apply(a, basis) for a in scores])


def projection(family, X):
    n = len(family)
    f = sparse.csr_matrix((np.ones(n), (np.arange(n), family)), shape=(n, max(family) + 1))
    if X is None:
        u = np.ones((n, 1)) / np.sqrt(n)
    else:
        x = np.asarray(X, dtype=float)
        if x.ndim != 2 or len(x) != n:
            raise ValueError('X must be the full n-row fixed-effects design')
        u, s, _ = np.linalg.svd(x, full_matrices=False)
        if len(s):
            u = u[:, s > np.finfo(float).eps * max(x.shape) * s.max()]
    return f, u


def unprojected(scores, f):
    views = [(a.matrix, a.basis, a.correction, a.basis) for a in scores]
    ii = _raw_gram(views)
    views = [((a @ f).tocsr(), u0, h, None if v is None else f.T @ v) for a, u0, h, v in views]
    ij = _raw_gram(views)
    views = [((f.T @ a).tocsr(), None if u0 is None else f.T @ u0, h, v) for a, u0, h, v in views]
    jj = _raw_gram(views)
    return np.stack((ii, ij, jj))


def project_gram(raw, f, u, ab):
    """Apply the same low-rank correction to stored or streamed raw traces."""
    ii, ij, jj = raw
    # For H=I-UU' and J=FF', HIH = I-UU' and HJH = J+B C B'.
    # Sparse scores act on B only once, including scores with GLS corrections.
    rank = u.shape[1]
    fu = f.T @ u
    basis = np.column_stack((u, f @ fu))
    eye = np.eye(rank)
    c = np.block([[fu.T @ fu, -eye], [-eye, np.zeros_like(eye)]])
    fab = [f.T @ v for v in ab]
    small = [basis.T @ v for v in ab]
    bc = [v @ c for v in ab]
    fbc = [v @ c for v in fab]
    cross = [m[:rank] @ c for m in small]
    cc = [m @ c for m in small]
    for i in range(len(ab)):
        for j in range(i + 1):
            ii[i, j] += (-2 * _inner(ab[i][:, :rank], ab[j][:, :rank])
                         + _inner(small[i][:rank, :rank], small[j][:rank, :rank]))
            ij[i, j] += (-_inner(fab[i][:, :rank], fab[j][:, :rank]) + _inner(bc[i], ab[j])
                         - _inner(cross[i], small[j][:rank]))
            jj[i, j] += 2 * _inner(fbc[i], fab[j]) + np.einsum('ij,ji->', cc[i], cc[j])
            ii[j, i], ij[j, i], jj[j, i] = ii[i, j], ij[i, j], jj[i, j]
    return np.stack((ii, ij, jj))
