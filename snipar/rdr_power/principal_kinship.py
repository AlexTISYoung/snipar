"""Certify an owned IBD matrix for use on principal subsets of its roster."""
import numpy as np
from scipy import sparse
from scipy.linalg.lapack import dpotrf

from .working_ibd import IBDCovariance


def _lower_bound(kinship):
    """Bound the spectral error of shifted Cholesky using the computed factor."""
    shift = 1e-4
    if not np.isfinite(kinship.data).all() or (kinship != kinship.T).nnz:
        return None
    n = kinship.shape[0]
    a = kinship.toarray(order="F")
    d = np.arange(n)
    a[d, d] -= shift
    lower, info = dpotrf(a, lower=1, clean=0, overwrite_a=1)
    if info != 0:
        return None
    eps = np.finfo(np.float64).eps
    gamma = (n+1)*eps/(1-(n+1)*eps)
    squared_norm = sum(np.dot(lower[j:, j], lower[j:, j]) for j in range(n))
    # |error| <= gamma(n+1) |L| |L|', bounded spectrally by gamma ||L||_F².
    # The factor of four also covers scalar summation and the shifted diagonal.
    error = 4*(gamma*squared_norm + eps*(np.max(np.abs(kinship.diagonal()))+shift))
    result = float(shift-error)
    return result if np.isfinite(result) and result > 0 else None


class CertifiedKinship:
    """Own a certified CSR and obtain every fitted working model from its rows."""

    @classmethod
    def prepare(cls, kinship, lookup, ids, budget_bytes):
        ids = list(ids)
        n = len(ids)
        if not n or n*n*np.dtype(np.float64).itemsize > budget_bytes:
            return None
        if len(set(ids)) != n or any(i not in lookup for i in ids):
            return None
        index = np.array([lookup[i] for i in ids], dtype=np.intp)
        if (kinship.shape[0] != kinship.shape[1] or len(np.unique(index)) != n
                or min(index) < 0 or max(index) >= kinship.shape[0]):
            return None
        try:
            # Indexed selection owns its buffers, including when rows are ordered
            # identically to the source. Callers may change their original GRM.
            parent = sparse.csr_matrix(kinship[index][:, index], dtype=np.float64)
            bound = _lower_bound(parent)
        except MemoryError:
            return None
        if bound is None:
            return None
        for array in (parent.data, parent.indices, parent.indptr):
            array.setflags(write=False)
        result = object.__new__(cls)
        result._parent = parent
        result._lookup = dict(zip(ids, range(n)))
        result.lower_bound = bound
        return result

    def principal(self, ids):
        ids = list(ids)
        if len(set(ids)) != len(ids) or any(i not in self._lookup for i in ids):
            raise ValueError("Expected distinct rows in the certified diploid IBD matrix")
        index = np.array([self._lookup[i] for i in ids], dtype=np.intp)
        return self._parent[index][:, index]

    def fitted(self, ids, families, fixed, outcome):
        # Construct the model here, on a fresh principal submatrix, so a
        # candidate covariance supplied separately can never inherit the proof.
        model = IBDCovariance(self.principal(ids), families, fixed)
        theta = model.fit(outcome)
        if theta.shape != (3,) or not np.isfinite(theta).all() or np.any(theta < 0):
            model.ensure_psd(theta)
        return model, theta
