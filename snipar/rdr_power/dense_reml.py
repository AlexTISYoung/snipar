"""Restricted likelihood and shared score operators for a single dense covariance block."""
import numpy as np
from scipy import linalg, sparse
from scipy.linalg import lapack

from .converged import BlockREML
from .quadratic import Quadratic


class DenseBlockREML(BlockREML):
    """Use the BlockREML optimizer and reuse each accepted single-block factorization."""

    def __init__(self, groups, x, y):
        if len(groups) != 1 or len(groups[0][0]) != 1:
            raise ValueError("DenseBlockREML requires one covariance block")
        super().__init__(groups, x, y)
        kernels, fixed, response = self.blocks[0]
        self.kernels, self.x, self.y = kernels[:, 0], fixed[0], response[0]
        self.theta = None

    def _likelihood(self, theta):
        if self.theta is not None and np.array_equal(theta, self.theta):
            return
        covariance = np.einsum("a,aij->ij", theta, self.kernels)
        factor, info = lapack.dpotrf(np.asfortranarray(covariance), lower=1, clean=0, overwrite_a=1)
        if info:
            raise np.linalg.LinAlgError("Covariance is not positive definite")
        solved = linalg.cho_solve((factor, True), np.column_stack((self.x, self.y)), check_finite=False)
        wx, wy = solved[:, :-1], solved[:, -1]
        fixed_factor = linalg.cho_factor(self.x.T @ wx, lower=True, check_finite=False)
        rhs = self.x.T @ wy
        beta = linalg.cho_solve(fixed_factor, rhs, check_finite=False)
        nll = (2*np.log(factor.diagonal()).sum() + 2*np.log(fixed_factor[0].diagonal()).sum()
               + self.y @ wy - rhs @ beta)
        self.theta = np.array(theta, copy=True)
        self.factor, self.fixed_factor, self.wx = factor, fixed_factor, wx
        self.z, self.nll = wy - wx @ beta, float(nll)
        self.projected = self.fisher = None

    def _derivatives(self):
        if self.projected is not None:
            return
        inverse, info = lapack.dpotri(self.factor, lower=1, overwrite_c=1)
        if info:
            raise np.linalg.LinAlgError("Cannot invert the covariance factor")
        for j in range(len(inverse)-1):
            inverse[j, j+1:] = inverse[j+1:, j]
        self.factor = None
        nuisance = linalg.solve_triangular(self.fixed_factor[0], self.wx.T, lower=True, check_finite=False)
        self.projected = inverse - nuisance.T @ nuisance
        kz = self.kernels @ self.z
        self.score = kz @ self.z - np.einsum("aij,ji->a", self.kernels, self.projected)
        ai = (kz @ self.projected) @ kz.T
        self.ai = (ai + ai.T)/2

    def _curvature(self):
        if self.fisher is None:
            products = self.projected @ self.kernels
            trace = np.einsum("aij,bji->ab", products, products)
            self.fisher = (trace + trace.T)/2
        return self.ai - self.fisher/2

    def operators(self, indices):
        """Return normalized efficient score matrices in block order at the last fitted state."""
        if self.theta is None:
            raise ValueError("Evaluate a covariance state before requesting score operators")
        self._derivatives()
        self._curvature()
        targets = np.eye(len(self.kernels))[:, indices]
        weights = linalg.solve(self.fisher, targets, assume_a="pos", check_finite=False)
        result = []
        for column in weights.T:
            combined = np.einsum("a,aij->ij", column, self.kernels)
            operator = self.projected @ combined @ self.projected
            result.append((operator + operator.T)/2)
        return result

    def state(self, theta, derivatives, *, curvature=False, return_kernel=False):
        self._likelihood(theta)
        if not derivatives:
            return self.nll
        self._derivatives()
        if not curvature:
            return self.nll, self.score, self.ai
        observed = self._curvature()
        if not return_kernel:
            return observed
        ids = self.rows[0][0]
        embed = sparse.csr_matrix((np.ones(len(ids)), (ids, np.arange(len(ids)))),
                                  shape=(self.roster_size, len(ids)))
        kernel = sparse.csr_matrix(self.operators([0])[0])
        return observed, Quadratic((embed @ kernel @ embed.T).tocsr())
