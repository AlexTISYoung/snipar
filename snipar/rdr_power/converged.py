"""Restricted likelihood for whole sibships and complete trios considered separately."""
import numpy as np
from scipy import linalg


class BlockREML:
    """Covariance blocks share coefficients and fixed effects across the component's sample."""

    def __init__(self, groups, x, y):
        valid = np.unique(np.concatenate([ii.ravel() for ii, _ in groups]))
        x = linalg.orth(x[valid])
        self.n, self.rank = x.shape
        if self.rank >= self.n:
            raise ValueError("No residual degrees of freedom in the component sample")
        measured = y[valid]
        y = measured - x @ (x.T @ measured)
        if np.linalg.norm(y) <= 32*np.finfo(float).eps*np.linalg.norm(measured):
            raise ValueError("Zero residual phenotype variance in the component sample")
        self.scale = float(y @ y / self.n)
        self.blocks = []
        for ids, kernels in groups:
            rows = np.searchsorted(valid, ids)
            self.blocks.append((kernels, x[rows], y[rows] / np.sqrt(self.scale)))

    def state(self, theta, derivatives, *, curvature=False):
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
            return (observed + observed.T)/2
        return nll, score, (ai + ai.T) / 2

    def fit(self, pilot, names):
        theta = np.asarray(pilot, dtype=float).copy()
        for iteration in range(81):
            nll, score, ai = self.state(theta, True)
            if not np.isfinite(ai).all() or np.linalg.cond(ai) > 1e13:
                raise ValueError(f"Average information is singular for the {names} REML fit")
            step = linalg.cho_solve(linalg.cho_factor(ai, lower=True), score)
            norm = float(np.sqrt(max(0., score @ step / 2)))
            if norm < 2e-5:
                observed = self.state(theta, True, curvature=True)
                try:
                    cov = linalg.cho_solve(linalg.cho_factor(observed, lower=True), np.eye(len(theta)))
                except linalg.LinAlgError as err:
                    raise ValueError(f"No positive observed curvature in the {names} REML fit") from err
                return dict(converged=True, conditional_se_a=float(self.scale*np.sqrt(cov[0,0])),
                            coefficients=dict(zip(names, (theta*self.scale).tolist())),
                            people=self.n, fixed_effect_rank=self.rank, iterations=iteration,
                            scaled_score=norm, minus2loglik_standardized=nll)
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


def fit_trios(ids, trio_ids, kernels, x, y, pilot):
    # Permute both the response and design into the trio covariance's ID order.
    locate = {sample: j for j, sample in enumerate(ids)}
    rows = np.array([[locate[sample] for sample in trio_ids]])
    design = np.stack([*kernels, np.eye(len(trio_ids))])[:, None]
    return BlockREML([(rows, design)], x, y).fit(pilot, ("a", "b", "c", "e"))
