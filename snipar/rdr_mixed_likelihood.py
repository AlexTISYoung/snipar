"""Restricted Gaussian likelihood for observed sibling contrasts and complete-trio means.

The retained contrast basis diagonalizes its diploid IBD block. Shape
coefficients plus a profiled covariance scale determine the conditional
covariance of the trio means. Fixed effects and all off-diagonal blocks are
retained. Individual covariance coefficients are signed, with positive
definiteness required on the error-contrast space.
"""
import threading

import numpy as np
from scipy import linalg
from scipy.linalg.lapack import dpotrf, dpotri, dpotrs


class MixedLikelihood:
    @classmethod
    def from_npz(cls, path, **kwargs):
        with np.load(path) as data:
            fields = ("lam", "DR", "DC", "Rm", "Bm", "Cm", "Xc", "Xm")
            args = {k: data[k] for k in fields}
            if "Hm" in data:
                args["Hm"] = data["Hm"]
            return cls(**args, **kwargs)

    def __init__(self, lam, DR, DC, Rm, Bm, Cm, Xc, Xm, Hm=None, series_order=24):
        self.lam = np.asarray(lam, dtype=float)
        self.nc, m = DR.shape
        if not self.nc or not m or self.lam.shape != (self.nc,):
            raise ValueError(
                "This joint likelihood requires both within-home contrasts and complete-trio means"
            )
        if any(k.shape != (m, m) for k in (Rm, Bm, Cm)) or DC.shape != DR.shape:
            raise ValueError("Mixed covariance kernel dimensions disagree")
        if Xc.shape[0] != self.nc or Xm.shape[0] != m or Xc.shape[1] != Xm.shape[1]:
            raise ValueError("Mixed fixed effects and kernel coordinates disagree")
        if not all(np.isfinite(x).all() for x in (lam, DR, DC, Rm, Bm, Cm, Xc, Xm)):
            raise ValueError("Nonfinite observed mixed model input")
        for k in (Rm, Bm, Cm):
            if not np.allclose(k, k.T, atol=2e-9, rtol=2e-9):
                raise ValueError("A trio-mean covariance kernel is asymmetric")

        if Hm is not None and (
            Hm.shape != (m, m) or not np.isfinite(Hm).all() or not np.allclose(Hm, Hm.T)
        ):
            raise ValueError("Invalid shared-home covariance in the retained means")
        self.has_home = Hm is not None
        p = Xc.shape[1]
        if p and np.linalg.matrix_rank(np.vstack([Xc, Xm])) != p:
            raise ValueError("Fixed-effect design is rank deficient in retained coordinates")
        self.raw_m, self.mean_projection = m, None
        # Remove fixed effects supported entirely among the family means now;
        # this preserves their full restricted likelihood up to a constant.
        if p and not np.any(Xc):
            q, _ = linalg.qr(Xm, mode="full")
            q = q[:, p:]
            if q.shape[1] == 0:
                raise ValueError("Mean fixed effects exhaust the complete-trio coordinates")
            self.mean_projection = q
            DR, DC = DR @ q, DC @ q
            Rm, Bm, Cm = (q.T @ v @ q for v in (Rm, Bm, Cm))
            if self.has_home:
                Hm = q.T @ Hm @ q
            m = q.shape[1]
            Xc, Xm = np.empty((self.nc, 0)), np.empty((m, 0))
        self.Xc, self.Xm = np.asarray(Xc, float), np.asarray(Xm, float)
        self.nx, self.m = Xm.shape[1], m
        self.df = self.nc + m - self.nx
        self.center = (self.lam.min() + self.lam.max()) / 2
        self.radius = (self.lam.max() - self.lam.min()) / 2
        if self.radius <= 1e-12:
            raise ValueError("Within-sibship direct kernel has no eigenvalue contrast")
        self.x = self.lam - self.center
        self.DR = np.ascontiguousarray(DR, dtype=float)
        self.DC = np.ascontiguousarray(DC, dtype=float)
        self.M = np.array(
            [Rm - self.center * np.eye(m), Bm, Cm] + ([Hm] if self.has_home else []), dtype=float
        )
        self.nshape = len(self.M)
        # Distinct nuisance covariances are needed after the retained-means
        # projection. The child--midparent derivative also has off-diagonal
        # contrast/mean blocks. Normalize away arbitrary kernel units.
        nuisance = self.M[1:].reshape(self.nshape - 1, -1)
        gram = nuisance @ nuisance.T
        gram[1, 1] += 2 * np.vdot(self.DC, self.DC).real
        norms = np.sqrt(np.diag(gram))
        if np.min(norms) <= 0 or np.linalg.matrix_rank(
            gram / np.outer(norms, norms), tol=2e-13
        ) < len(norms):
            raise ValueError(
                "The retained design cannot identify all requested parental and household covariance directions"
            )
        self.M = (self.M + self.M.transpose(0, 2, 1)) / 2
        self.il = np.tril_indices(m)
        self.mp = self.M[:, self.il[0], self.il[1]]
        self.diag_indices = np.flatnonzero(self.il[0] == self.il[1])
        self.off = np.where(self.il[0] == self.il[1], 1.0, 2.0)
        self.order = int(series_order)
        self.poly = self._build_series() if self.order > 0 else None
        self.basis = (
            np.polynomial.chebyshev.chebvander(self.x / self.radius, self.order)
            if self.order
            else None
        )
        self._local = threading.local()
        self._initial_lock = threading.Lock()
        self._initial_metrics = {}

    def _cross(self, weights):
        r, c = self.DR, self.DC
        wr = weights[:, None] * r
        wc = weights[:, None] * c
        mix = r.T @ wc
        return np.array([((r.T @ wr)[self.il]), ((mix + mix.T)[self.il]), ((c.T @ wc)[self.il])])

    def _build_series(self):
        # Store Chebyshev moments of the three cross blocks in packed form.
        if not 2 <= self.order <= 60:
            raise ValueError("Use series_order=0 for direct products, or an order from 2 to 60")
        q = self.x / self.radius
        prev = np.ones_like(q)
        vals = np.empty((self.order + 1, 3, len(self.il[0])))
        vals[0] = self._cross(prev)
        now = q.copy()
        for k in range(1, self.order + 1):
            vals[k] = self._cross(now)
            now, prev = 2 * q * now - prev, now
        return vals.reshape(3 * (self.order + 1), -1)

    def _sblocks(self, shape, v):
        u, b, c = shape[:3]
        t = u * self.radius
        # 1/(1+t*x) has an analytic, geometrically decaying Chebyshev series
        # on [-1,1]. Require a near-roundoff tail for both it and its derivative.
        rad = np.sqrt(max(0.0, 1 - t * t))
        q = -t / (1 + rad)
        k = self.order
        use = (
            self.poly is not None
            and rad > 0.3
            and (k + 1) * abs(q) ** k / ((1 - abs(q)) ** 2 * rad**3) < 2e-14
        )
        cached = getattr(self._local, "radial", None)
        if cached is not None and cached[0] == u:
            _, m0, m1, coef, prime = cached
        elif use:
            # At the fitted shape, nearby nuisance perturbations use precisely
            # the same two radial integrals. Keep them once per worker thread.
            # Drop high-order terms only under the same derivative-tail check.
            while k > 2 and k * abs(q) ** (k - 1) / ((1 - abs(q)) ** 2 * rad**3) < 2e-14:
                k -= 1
            powers = q ** np.arange(k + 1)
            coef = 2 * powers / rad
            prime = t * powers / rad**3
            prime[1:] -= np.arange(1, k + 1) * powers[:-1] / (rad**2 * (1 + rad))
            prime *= 2 * self.radius
            coef[0] /= 2
            prime[0] /= 2
            series = self.poly.reshape(self.order + 1, -1)[: k + 1]
            m0, m1 = (np.stack([coef, prime]) @ series).reshape(2, 3, -1)
            self._local.radial = (u, m0, m1, coef, prime)
        else:
            m0 = self._cross(1 / v)
            m1 = self._cross(-self.x / v**2)
            coef = prime = None
            self._local.radial = (u, m0, m1, coef, prime)
        mix = np.array([u * u, u * c, c * c])
        terms = np.array(
            [mix @ m0, np.array([2 * u, c, 0.0]) @ m0 + mix @ m1, np.array([0.0, u, 2 * c]) @ m0]
        )
        s = shape @ self.mp - terms[0]
        s[self.diag_indices] += 1
        ds = self.mp.copy()
        ds[0] -= terms[1]
        ds[2] -= terms[2]
        return s, ds

    def project_data(self, yc, ym):
        yc = np.asarray(yc, dtype=float)
        ym = np.asarray(ym, dtype=float)
        if (
            yc.shape != (self.nc,)
            or ym.shape != (self.raw_m,)
            or not np.isfinite(yc).all()
            or not np.isfinite(ym).all()
        ):
            raise ValueError("Phenotype must be finite on the complete prepared projection")
        return yc, self.mean_projection.T @ ym if self.mean_projection is not None else ym

    def _contrast_rhs(self, yc, u, v):
        """Right-hand sides and shape derivatives for conditional trio means."""
        co, prime = self._local.radial[3:]
        if co is None:
            inv = yc / v
            dinv = -self.x * inv / v
            rhs = np.column_stack([inv, dinv])
            return self.DR.T @ rhs, self.DC.T @ rhs
        saved = getattr(self._local, "trait", None)
        if saved is None or saved[0] is not yc:
            weighted = yc[:, None] * self.basis
            rr = self.DR.T @ weighted
            cc = self.DC.T @ weighted
            self._local.trait = (yc, rr, cc)
        else:
            _, rr, cc = saved
        vcoef = np.column_stack([co, prime])
        return rr[:, : len(co)] @ vcoef, cc[:, : len(co)] @ vcoef

    def _schur_state(self, shape, v, yc, ym, fac, ds):
        u, _, c = shape[:3]
        rr, cc = self._contrast_rhs(yc, u, v)
        z = ym - u * rr[:, 0] - c * cc[:, 0]
        sol, info = dpotrs(fac, z, lower=1)
        if info:
            return None
        yc_inverse = yc / v
        q = yc @ yc_inverse + z @ sol
        scale = q / self.df
        if not np.isfinite(scale) or scale <= 0:
            return None
        lp = np.log(v).sum() + 2 * np.log(fac.diagonal()).sum()
        obj = (lp + self.df * np.log(scale)) / 2
        weights = (sol[self.il[0]] * sol[self.il[1]]) * self.off
        qinfo = ds @ weights
        qinfo[0] += self.x @ (yc_inverse * yc_inverse) + 2 * sol @ (
            rr[:, 0] + u * rr[:, 1] + c * cc[:, 1]
        )
        qinfo[2] += 2 * sol @ cc[:, 0]
        inverse, info = dpotri(fac, lower=1, overwrite_c=1)
        if info:
            return None
        tr = ds @ (inverse[self.il] * self.off)
        tr[0] += (self.x / v).sum()
        return float(obj), (tr - qinfo / scale) / 2, float(scale), qinfo / scale

    def _state(self, shape, yc, ym):
        u, b, c = shape[:3]
        v = 1 + u * self.x
        if not np.isfinite(shape).all() or v.min() <= 0:
            return None
        packed, ds = self._sblocks(shape, v)
        smat = np.empty((self.m, self.m), order="F")
        smat[self.il] = packed
        fact, info = dpotrf(smat, lower=1, overwrite_a=1, clean=0)
        if info:
            return None
        if self.nx == 0:
            return self._schur_state(shape, v, yc, ym, fact, ds)
        w0, y0 = np.column_stack([yc, self.Xc]), np.column_stack([ym, self.Xm])
        inv_rhs = w0 / v[:, None]
        z = y0 - u * (self.DR.T @ inv_rhs) - c * (self.DC.T @ inv_rhs)
        sol, info = dpotrs(fact, z, lower=1)
        if info:
            return None
        wr, wc = self.DR @ sol, self.DC @ sol
        left = (w0 - u * wr - c * wc) / v[:, None]
        gg = inv_rhs.T @ w0 + z.T @ sol
        lp = np.log(v).sum() + 2 * np.log(fact.diagonal()).sum()
        gf = linalg.cho_factor(gg[1:, 1:], lower=True, check_finite=False)
        gi = linalg.cho_solve(gf, np.eye(self.nx), check_finite=False)
        lp += 2 * np.log(gf[0].diagonal()).sum()
        beta = gi @ gg[1:, 0]
        qv = gg[0, 0] - gg[0, 1:] @ beta
        transform = np.r_[1.0, -beta]
        scale = qv / self.df
        if not np.isfinite(scale) or scale <= 0:
            return None
        obj = (lp + self.df * np.log(scale)) / 2
        # Derivatives of quadratic forms for y and the fixed-effect columns.
        kq = np.array(
            [
                left.T @ (self.x[:, None] * left)
                + left.T @ wr
                + wr.T @ left
                + sol.T @ self.M[0] @ sol,
                sol.T @ self.M[1] @ sol,
                left.T @ wc + wc.T @ left + sol.T @ self.M[2] @ sol,
            ]
            + ([sol.T @ self.M[3] @ sol] if self.has_home else [])
        )
        invs, info = dpotri(fact, lower=1, overwrite_c=1)
        if info:
            return None
        tr = ds @ (invs[self.il] * self.off)
        tr[0] += (self.x / v).sum()
        tr -= np.einsum("ij,kji->k", gi, kq[:, 1:, 1:])
        ypkpy = np.einsum("i,kij,j->k", transform, kq, transform)
        # ypkpy/scale also gives twice the observed scale-shape information.
        grad = 0.5 * (tr - ypkpy / scale)
        return float(obj), grad, float(scale), ypkpy / scale

    def evaluate(self, shape, yc, ym):
        """Return (profiled NLL, gradient, scale, twice the scale-shape curvature), or None outside PD."""
        yc, ym = self.project_data(yc, ym)
        return self._state(np.asarray(shape, float), yc, ym)

    def _hessian(self, r, yc, ym):
        cols = []
        for j in range(self.nshape):
            step = (1 + abs(r[j])) * 2e-5
            e = np.zeros(self.nshape)
            for _ in range(15):
                e[j] = step
                p = self._state(r + e, yc, ym)
                m = self._state(r - e, yc, ym)
                if p is not None and m is not None:
                    break
                step /= 2
            else:
                raise linalg.LinAlgError(
                    "Restricted likelihood curvature unavailable near singular covariance"
                )
            cols.append((p[1] - m[1]) / (2 * step))
        h = np.column_stack(cols)
        return (h + h.T) / 2

    def _starting_metric(self, r, yc, ym, st):
        """Profile Fisher curvature depends on the design and starting shape."""
        key = tuple(r)
        with self._initial_lock:
            if key in self._initial_metrics:
                return self._initial_metrics[key].copy()
            # W is affine in shape. Hence -d_j tr(P K_i) = tr(P K_j P K_i);
            # 2*profile_gradient plus the returned quadratic recovers the trace.
            def trace(state):
                return 2 * state[1] + state[3]

            cols = []
            for j in range(self.nshape):
                step = (1 + abs(r[j])) * 2e-5
                e = np.zeros(self.nshape)
                for _ in range(15):
                    e[j] = step
                    a = self._state(r + e, yc, ym)
                    b = self._state(r - e, yc, ym)
                    if a is not None and b is not None:
                        break
                    step /= 2
                else:
                    raise linalg.LinAlgError("Cannot initialize score on covariance boundary")
                cols.append((trace(b) - trace(a)) / (2 * step))
            h = np.column_stack(cols)
            fisher = (h + h.T) / 4 - np.outer(trace(st), trace(st)) / (2 * self.df)
            vals, basis = linalg.eigh(fisher)
            if vals.min() <= 0 or vals.min() < 1e-12 * vals.max():
                raise ValueError(
                    "The fixed effects leave the requested covariance directions unidentified"
                )
            self._initial_metrics[key] = (basis / vals) @ basis.T
            return self._initial_metrics[key].copy()

    def fit(self, yc, ym, initial=None, *, compute_se=True, max_iter=60):
        yc, ym = self.project_data(yc, ym)
        initial = np.array(
            [0.4, 0.0, 0.0, 0.6] + ([0.0] if self.has_home else []) if initial is None else initial,
            dtype=float,
        )
        if self.has_home and initial.shape == (4,):
            initial = np.r_[initial, 0.0]
        if initial.shape != (self.nshape + 1,):
            raise ValueError("initial must contain (a,b,c,e[,h])")
        init_scale = initial[3] + self.center * initial[0]
        r = (
            initial[[0, 1, 2, 4] if self.has_home else [0, 1, 2]] / init_scale
            if init_scale > 0
            else np.zeros(self.nshape)
        )
        st = self._state(r, yc, ym)
        if st is None:
            r = np.zeros(self.nshape)
            st = self._state(r, yc, ym)
        if st is None:
            raise ValueError("Positive phenotype residual variance required")
        H = self._starting_metric(r, yc, ym, st)
        norm = np.inf
        ok = False
        for it in range(max_iter + 1):
            obj, g, scale, hscale = st
            norm = float(np.sqrt(max(0.0, g @ H @ g)))
            if norm < 2e-6:
                ok = True
                break
            if it == max_iter:
                break
            step = -H @ g
            for _ in range(35):
                trial = self._state(r + step, yc, ym)
                if trial is not None and trial[0] <= obj + min(-1e-4 * norm * norm, 0.0) + 1e-9:
                    break
                step *= 0.5
                # update sufficient decrease for the actual step
                norm *= np.sqrt(0.5)
            else:
                break
            s = step
            gg = trial[1] - g
            den = s @ gg
            if den > np.linalg.norm(s) * np.linalg.norm(gg) * 1e-12:
                W = np.eye(self.nshape) - np.outer(s, gg) / den
                H = W @ H @ W.T + np.outer(s, s) / den
            r += step
            st = trial
        obj, g, scale, hscale = st
        theta = scale * np.r_[r[:3], 1 - self.center * r[0], r[3:]]
        npar = len(theta)
        cov = np.full((npar, npar), np.nan)
        curv_ok = False
        if compute_se:
            try:
                Hp = self._hessian(r, yc, ym)
                inv = linalg.cho_solve(linalg.cho_factor(Hp, lower=True), np.eye(self.nshape))
                norm = float(np.sqrt(max(0.0, g @ inv @ g)))
                ok = norm < 2e-5
                # Recover full covariance from the profiled shape curvature
                # and the exact observed curvature in log(scale).
                v = hscale / self.df
                natural = np.empty((npar, npar))
                natural[0, 0] = 2 / self.df + v @ inv @ v
                natural[0, 1:] = natural[1:, 0] = -v @ inv
                natural[1:, 1:] = inv
                jac = np.zeros((npar, npar))
                jac[:, 0] = theta
                jac[:3, 1:4] = scale * np.eye(3)
                if self.has_home:
                    jac[4, 4] = scale
                jac[3, 1] = -scale * self.center
                cov = jac @ natural @ jac.T
                curv_ok = True
            except linalg.LinAlgError:
                ok = False
        return dict(
            theta=theta,
            converged=bool(ok),
            score_norm=norm,
            iterations=it,
            nll=obj,
            covariance=cov,
            se_a=float(np.sqrt(cov[0, 0])),
            curvature_positive=curv_ok if compute_se else None,
            information="observed" if compute_se else None,
        )
