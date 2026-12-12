"""Restricted likelihood for whole sibships and complete trios considered separately."""
import numpy as np
from scipy import linalg, sparse
from .quadratic import Quadratic


class BlockREML:
    """Covariance blocks share coefficients and fixed effects across the component's sample."""

    pilot_only = False

    def __init__(self, groups, x, y):
        self.pilot_only = y is None
        self.roster_size = len(x) if self.pilot_only else len(y)
        self.rows = [ii for ii, _ in groups]
        valid = np.unique(np.concatenate([ii.ravel() for ii, _ in groups]))
        x = linalg.orth(x[valid])
        self.n, self.rank = x.shape
        if self.rank >= self.n:
            raise ValueError("No residual degrees of freedom in the component sample")
        if self.pilot_only:
            # The expected information and score operator need no phenotype.
            y = np.zeros(self.n)
            self.scale = 1.0
        else:
            measured = y[valid]
            y = measured - x @ (x.T @ measured)
            if np.linalg.norm(y) <= 32*np.finfo(float).eps*np.linalg.norm(measured):
                raise ValueError("Zero residual phenotype variance in the component sample")
            self.scale = float(y @ y / self.n)
        self.blocks = []
        for ids, kernels in groups:
            rows = np.searchsorted(valid, ids)
            self.blocks.append((kernels, x[rows], y[rows] / np.sqrt(self.scale)))

    def state(self, theta, derivatives, *, curvature=False, return_kernel=False):
        """Minus twice restricted log likelihood, twice the score and average information."""
        precision = np.zeros((self.rank, self.rank))
        rhs = np.zeros(self.rank)
        logdet = 0.
        ywy = 0.
        cached = []
        for kernels, x, y in self.blocks:
            v = np.einsum("a,agij->gij", theta, kernels)
            # Cholesky enforces positive definiteness for signed coefficients.
            lower = np.linalg.cholesky(v)
            logdet += 2*np.log(np.diagonal(lower, axis1=1, axis2=2)).sum()
            xy = np.concatenate((x, y[..., None]), axis=2)
            if len(v) == 1:
                wxy = linalg.cho_solve((lower[0], True), xy[0], check_finite=False)[None]
            else:
                wxy = np.linalg.solve(lower.swapaxes(1, 2), np.linalg.solve(lower, xy))
            wx, wy = wxy[:, :, :-1], wxy[:, :, -1]
            precision += np.einsum("gip,giq->pq", x, wx)
            rhs += np.einsum("gip,gi->p", x, wy)
            ywy += np.sum(y * wy)
            if derivatives:
                cached.append((kernels, lower, x, wx, wy))
        cf = linalg.cho_factor(precision, lower=True, check_finite=False)
        beta = linalg.cho_solve(cf, rhs, check_finite=False)
        nll = float(logdet + 2*np.log(cf[0].diagonal()).sum() + ywy - rhs @ beta)
        if not derivatives:
            return nll
        count = len(theta)
        score = np.zeros(count)
        ai = np.zeros((count, count))
        atu = np.zeros((count, self.rank))
        fixed_cov = linalg.cho_solve(cf, np.eye(self.rank), check_finite=False)
        if curvature:
            trace = np.zeros((count, count))
            fixed_trace = np.zeros((count, self.rank, self.rank))
            kernel_blocks = []
        whitened = []
        for kernels, lower, x, wx, wy in cached:
            z = wy - wx @ beta
            if len(lower) == 1:
                w = linalg.cho_solve((lower[0], True), np.eye(len(lower[0])),
                                     check_finite=False)[None]
            else:
                eye = np.broadcast_to(np.eye(lower.shape[-1]), lower.shape)
                w = np.linalg.solve(lower.swapaxes(1, 2), np.linalg.solve(lower, eye))
            kd = np.einsum("agij,gj->gia", kernels, z)
            diagonal_p = w - (wx @ fixed_cov) @ wx.swapaxes(1, 2)
            score += np.einsum("gia,gi->a", kd, z) - np.einsum("agij,gji->a", kernels, diagonal_p)
            if curvature:
                # Expected information with the global fixed-effect projection.
                wd = w @ kernels
                du = kernels @ wx
                wdu = w @ du
                trace += np.einsum("agij,bgji->ab", wd, wd)
                trace -= 2*np.einsum("agip,bgip->ab", du @ fixed_cov, wdu)
                fixed_trace += np.einsum("gip,agiq->apq", wx, du)
                if return_kernel:
                    kernel_blocks.append((kernels, w, wx))
            if len(lower) == 1:
                wk = linalg.solve_triangular(lower[0], kd[0], lower=True, check_finite=False)[None]
            else:
                wk = np.linalg.solve(lower, kd)
            vx = lower.swapaxes(1, 2) @ wx
            atu += np.einsum("gia,gip->ap", wk, vx)
            whitened.append((wk, vx))
        coef = fixed_cov @ atu.T
        for wk, vx in whitened:
            residual = wk - vx @ coef
            ai += np.einsum("gia,gib->ab", residual, residual)
        if curvature:
            fc = fixed_trace @ fixed_cov
            trace += np.einsum("apq,bqp->ab", fc, fc)
            observed = ai - trace/2
            observed = (observed + observed.T)/2
            if return_kernel:
                # trace = 2 times the expected Fisher information.
                if self.pilot_only and np.linalg.cond(trace) > 1e12:
                    raise ValueError("The four trio RDR variance components are numerically unidentified")
                target = np.eye(1, count)[0]
                weights = linalg.solve((trace + trace.T)/2, target, assume_a="pos")
                kernel = self._assemble(kernel_blocks, fixed_cov, weights)
                return observed, kernel
            return observed
        return nll, score, (ai + ai.T) / 2

    def _assemble(self, blocks, fixed_cov, weights):
        """Embed P L P on the roster, with L the nuisance-orthogonal combination.

        P = W - U U', where W is block diagonal and U is global. The sparse
        piece W L W is complemented by two small fixed-effect corrections.
        """
        root = linalg.cholesky(fixed_cov, lower=True)
        rank = self.rank
        basis = np.zeros((self.roster_size, 2*rank))
        cross = np.zeros((rank, rank))
        row, col, values = [], [], []
        for ids, (kernels, w, wx) in zip(self.rows, blocks):
            derivative = np.einsum("a,agij->gij", weights, kernels)
            wl = w @ derivative
            block = wl @ w
            block = (block + block.swapaxes(1, 2))/2
            u = wx @ root
            basis[ids, :rank] = u
            basis[ids, rank:] = wl @ u
            cross += np.einsum("gip,giq->pq", u, derivative @ u)
            row.append(np.broadcast_to(ids[:, :, None], block.shape).ravel())
            col.append(np.broadcast_to(ids[:, None, :], block.shape).ravel())
            values.append(block.ravel())
        shape = (self.roster_size, self.roster_size)
        matrix = sparse.csr_matrix((np.concatenate(values),
                                    (np.concatenate(row), np.concatenate(col))), shape=shape)
        correction = np.block([[(cross+cross.T)/2, -np.eye(rank)],
                               [-np.eye(rank), np.zeros((rank, rank))]])
        return Quadratic(matrix, basis, correction)

    def score_kernel(self, theta):
        """Fisher-normalized additive score at theta in original phenotype units.

        At a REML root its quadratic equals the fitted additive coefficient.
        The realized Hessian instead gives the local derivative of the root
        with respect to phenotype products and need not have unit response.
        """
        _, kernel = self.state(np.asarray(theta)/self.scale, True, curvature=True, return_kernel=True)
        return kernel

    def fit(self, pilot, names, *, return_kernel=False):
        if self.pilot_only:
            raise ValueError("A response is required to fit REML")
        theta = np.asarray(pilot, dtype=float).copy()
        tolerance = 1e-7 if return_kernel else 2e-5
        for iteration in range(86 if return_kernel else 81):
            nll, score, ai = self.state(theta, True)
            if not np.isfinite(ai).all() or np.linalg.cond(ai) > 1e13:
                raise ValueError(f"Average information is singular for the {names} REML fit")
            step = linalg.cho_solve(linalg.cho_factor(ai, lower=True), score)
            norm = float(np.sqrt(max(0., score @ step / 2)))
            if norm < tolerance:
                observed = self.state(theta, True, curvature=True, return_kernel=return_kernel)
                extra = {}
                if return_kernel:
                    observed, kernel = observed
                    extra['kernel'] = kernel
                try:
                    cov = linalg.cho_solve(linalg.cho_factor(observed, lower=True), np.eye(len(theta)))
                except linalg.LinAlgError as err:
                    raise ValueError(f"No positive observed curvature in the {names} REML fit") from err
                return dict(converged=True, conditional_se_a=float(self.scale*np.sqrt(cov[0,0])),
                            coefficients=dict(zip(names, (theta*self.scale).tolist())),
                            people=self.n, fixed_effect_rank=self.rank, iterations=iteration,
                            scaled_score=norm, minus2loglik_standardized=nll, **extra)
            if return_kernel and iteration >= 80:
                # Near a stationary point, average-information iterations can
                # contract slowly when observed and expected curvature differ.
                if norm >= 1e-4:
                    break
                try:
                    observed = self.state(theta, True, curvature=True)
                    step = linalg.cho_solve(linalg.cho_factor(2*observed, lower=True), score)
                except linalg.LinAlgError:
                    break
            alpha = 1.
            while alpha >= 1e-8:
                trial = theta + alpha*step
                try:
                    candidate = self.state(trial, False)
                except np.linalg.LinAlgError:
                    candidate = np.inf
                if candidate <= nll + 1e-13*max(1., abs(nll)):
                    break
                alpha /= 2
            else:
                break
            theta = trial
        raise ValueError(f"Component REML {names} failed to converge (scaled score {norm:.4g})")


def fit_trios(ids, trio_ids, kernels, x, y, pilot, *, return_kernel=False, dense=False):
    # Permute both the response and design into the trio covariance's ID order.
    locate = {sample: j for j, sample in enumerate(ids)}
    rows = np.array([[locate[sample] for sample in trio_ids]])
    design = np.stack([*kernels, np.eye(len(trio_ids))])[:, None]
    model = BlockREML
    if dense:
        from .dense_reml import DenseBlockREML
        model = DenseBlockREML
    return model([(rows, design)], x, y).fit(pilot, ("a", "b", "c", "e"), return_kernel=return_kernel)


def trio_score_kernel(rows, kernels, x, theta):
    """Complete-trio efficient quadratic at externally fitted raw coefficients.

    rows maps the ordered trio matrices onto the full roster. The final
    identity covariance is implicit. This also supports repeated outcomes
    for which the component fits were computed independently or cached.
    """
    from .trio import quadratic_system

    rows = np.asarray(rows, dtype=int).ravel()
    x = np.asarray(x, dtype=float)
    if (x.ndim != 2 or len(rows) < 2 or np.any(rows < 0) or np.any(rows >= len(x))
            or len(np.unique(rows)) != len(rows)):
        raise ValueError("Expected unique complete-trio rows on the full fixed-effects roster")
    if len(kernels) != 3 or len(theta) != 4 or any(k.shape != (len(rows), len(rows)) for k in kernels):
        raise ValueError("Expected R, B and C in trio order and four variance coefficients")
    fixed = x[rows]
    intercept_only = (fixed.shape[1] == 1 and fixed[0, 0] != 0
                      and np.all(fixed == fixed[0, 0]))
    a, _, _ = quadratic_system([*kernels, np.eye(len(rows))], theta,
                               direct_kernel=True, fixed=None if intercept_only else fixed)
    # Sort the local matrix once so that the embedded CSR has sorted indices.
    order = np.argsort(rows)
    rows = rows[order]
    n = len(x)
    indptr = np.zeros(n+1, dtype=np.int64)
    indptr[rows+1] = len(rows)
    np.cumsum(indptr, out=indptr)
    data = a[np.ix_(order, order)].ravel()
    indices = np.tile(rows.astype(np.int32), len(rows))
    return Quadratic(sparse.csr_matrix((data, indices, indptr), shape=(n, n)))
