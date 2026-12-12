"""Restricted likelihood for cohort masks that do not admit the mixed block solver."""
import numpy as np
from scipy import linalg, optimize


def _error_basis(x):
    """Return an orthonormal basis perpendicular to the estimable mean design."""
    if not x.shape[1] or not np.any(x):
        return None
    q, r, _ = linalg.qr(x, mode="full", pivoting=True, check_finite=False)
    diag = np.abs(r.diagonal())
    rank = np.count_nonzero(diag > diag.max() * np.finfo(float).eps * max(x.shape))
    if rank == len(x):
        raise ValueError("Fixed effects exhaust the phenotype error-contrast space")
    return q[:,rank:]


def _finish(names, theta, observed, gradient, iterations, nll, dropped):
    size = len(names)
    try:
        fac = linalg.cho_factor(observed, lower=True, check_finite=True)
        covariance = linalg.cho_solve(fac, np.eye(size), check_finite=False)
        norm = np.sqrt(max(0., gradient @ covariance @ gradient))
        ok = np.isfinite(norm) and norm < 2e-5
    except (linalg.LinAlgError, ValueError):
        covariance = np.full((size, size), np.nan)
        norm, ok = np.inf, False
    return dict(names=names, theta=theta, covariance=covariance,
                se_a=float(np.sqrt(covariance[0,0])), converged=bool(ok),
                score_norm=float(norm), nll=float(nll), iterations=int(iterations),
                curvature_positive=bool(np.isfinite(covariance[0,0])),
                information="observed", dropped=dropped)


def _diagonal(lam, y, x, household):
    # The intercept and all home-constant columns already vanish in sibling
    # contrasts. Varying covariates require a second error-contrast operation.
    q = _error_basis(x)
    if q is not None:
        k = q.T @ (lam[:,None] * q)
        lam, evec = linalg.eigh(k, driver="evd", check_finite=False, overwrite_a=True)
        y = evec.T @ (q.T @ y)
    df = len(y)
    center = lam.mean()
    t = lam - center
    if df < 2 or np.ptp(lam) < 1e-12 * max(1., np.max(np.abs(lam))):
        raise ValueError("Additive IBD is indistinguishable from residual variance in the retained data")
    sq = y*y
    if not np.any(sq > 0):
        raise ValueError("The residualized phenotype has zero variance")
    lo, hi = -1./t.max(), -1./t.min()
    def objective(shape):
        v = 1. + shape*t
        if v.min() <= 0: return np.inf
        return .5 * (np.log(v).sum() + df * np.log(np.mean(sq/v)))
    # Search each sampled basin on the full positive-definite interval, with
    # extra interior points near each potentially singular endpoint.
    edge = np.logspace(-12,-2,15)
    u = np.unique(np.r_[np.linspace(.001,.999,101), edge, 1.-edge])
    grid = np.unique(np.r_[lo + u*(hi-lo), 0.])
    losses = np.array([objective(s) for s in grid])
    minima = 1 + np.flatnonzero((losses[1:-1] <= losses[:-2]) & (losses[1:-1] <= losses[2:]))
    if not len(minima) or min(losses[0],losses[-1]) < np.min(losses[minima]):
        raise ValueError("Sibling restricted likelihood reaches the singular covariance boundary")
    fits = [optimize.minimize_scalar(objective, bounds=(grid[j-1],grid[j+1]), method="bounded",
                                     options={"xatol":1e-13}) for j in minima]
    best = min(fits, key=lambda v:v.fun)
    shape = best.x
    # Bounded minimization can stop when log likelihood values tie at
    # machine precision. Refine the same interior solution using its score
    # so small differences in sparse accumulation order do not move it.
    def derivative(shape):
        inv = 1./(1.+shape*t)
        w = sq*inv
        return .5*(np.sum(t*inv)-df*np.dot(w,t*inv)/w.sum())
    loc = minima[next(i for i,v in enumerate(fits) if v is best)]
    left, right = grid[loc-1], grid[loc+1]
    if derivative(left) <= 0 <= derivative(right):
        polished, info = optimize.brentq(derivative,left,right,xtol=1.e-14,full_output=True)
        loss = objective(polished)
        if loss <= best.fun + 32*np.finfo(float).eps*max(1.,df,abs(best.fun)):
            shape = polished
            best.fun = loss
            best.nfev += info.function_calls
    scale = np.mean(sq/(1.+shape*t))
    a = scale*shape
    theta = np.array([a,scale-a*center])
    v = theta[0]*lam + theta[1]
    k = np.stack([lam, np.ones(df)])
    gradient = .5 * k @ ((1.-sq/v)/v)
    observed = .5 * (k*((2.*sq/v-1.)/v**2)) @ k.T
    dropped = {s:"vanishes after projection" for s in (["b","c","h"] if household else ["b","c"])}
    return _finish(["a","e"], theta, observed, gradient, best.nfev, best.fun, dropped)


def _keep_components(kernels):
    # Determine nuisance redundancy first, then determine whether a can be
    # identified separately from their complete span. Give e priority over h.
    outer = max(linalg.norm(v) for v in kernels.values())
    unit = {}
    dropped = {}
    for name in ("e","b","c","h","a"):
        if name not in kernels: continue
        v = kernels[name].copy()
        norm = linalg.norm(v)
        if norm > 1e-12 * outer:
            v /= norm
            for _ in range(2):
                for base in unit.values():
                    v -= np.vdot(base, v) * base
            residual = linalg.norm(v)
        else:
            residual = 0.
        if residual > 1e-9:
            unit[name] = v/residual
        elif name == "a":
            raise ValueError("Additive IBD lies in the span of the retained nuisance covariance kernels")
        else:
            dropped[name] = "vanishing or redundant on the error-contrast space"
    return [s for s in ("a","b","c","e","h") if s in unit], dropped


def _dense(kernels, x, y):
    q = _error_basis(x)
    if q is not None:
        kernels = {s:q.T@v@q for s,v in kernels.items()}
        y = q.T@y
    df = len(y)
    names, dropped = _keep_components(kernels)
    k = [kernels[s] for s in names]
    scale = y@y/df
    if not scale > 0:
        raise ValueError("The residualized phenotype has zero variance")
    theta = np.zeros(len(k))
    theta[names.index("e")] = scale

    def state(w, derivatives):
        covariance = sum(t*v for t,v in zip(w,k))
        fac = linalg.cholesky(covariance, lower=True, check_finite=False)
        z = linalg.solve_triangular(fac,y,lower=True,check_finite=False)
        nll = .5*(2.*np.log(fac.diagonal()).sum() + z@z - df)
        if not derivatives: return nll
        # Whitening keeps the expected information a Gram matrix and avoids
        # cancellation between nonsymmetric products under weak identification.
        whitened = []
        for v in k:
            left = linalg.solve_triangular(fac,v,lower=True,check_finite=False)
            wv = linalg.solve_triangular(fac,left.T,lower=True,check_finite=False)
            whitened.append((wv+wv.T)/2.)
        kz = np.column_stack([v@z for v in whitened])
        grad = .5*(np.array([v.trace() for v in whitened])-z@kz)
        fisher = .5*np.array([[np.vdot(v,u) for u in whitened] for v in whitened])
        observed = kz.T@kz-fisher
        return nll, grad, fisher, (observed+observed.T)/2.

    for it in range(81):
        nll, gradient, fisher, observed = state(theta, True)
        # Fisher scoring gives a descent direction away from the local
        # quadratic region. Positive observed curvature permits Newton steps.
        try:
            curvature = linalg.cho_factor(observed,lower=True)
        except linalg.LinAlgError:
            try:
                curvature = linalg.cho_factor(fisher,lower=True)
            except linalg.LinAlgError:
                # Signed covariance models can approach a singular maximum
                # on tiny data sets. Preserve the convergence diagnostic.
                break
        step = linalg.cho_solve(curvature,gradient)
        if gradient@step < 1e-12 or it == 80: break
        alpha = 1.
        while alpha > 1e-9:
            trial = theta-alpha*step
            try:
                new = state(trial, False)
            except linalg.LinAlgError:
                new = np.inf
            if np.isfinite(new) and new <= nll + 1e-13*max(1.,abs(nll)):
                theta = trial
                break
            alpha *= .5
        else:
            break
    return _finish(names,theta,observed,gradient,it,nll,dropped)


def fit_subset(design_dict, yc, ym, household=True):
    """Fit a single restricted covariance on degenerate mixture designs.

    Variance coefficients are signed on the positive-definite restricted
    domain. Return the observed-curvature covariance on the fitted coefficient
    order in names and identify any unestimable nuisance columns in dropped.
    """
    d = design_dict
    lam = np.asarray(d["lam"],dtype=float)
    yc, ym = np.asarray(yc,dtype=float), np.asarray(ym,dtype=float)
    x = np.vstack((d["Xc"], d["Xm"]))
    y = np.r_[yc,ym]
    nc, nm = len(lam),len(ym)
    if yc.shape != (nc,) or ym.ndim!=1 or len(x)!=len(y) or len(y)<2:
        raise ValueError("Incorrect number of retained phenotypes for subset REML")
    if not (np.isfinite(x).all() and np.isfinite(y).all() and np.isfinite(lam).all()):
        raise ValueError("Nonfinite subset likelihood input")
    if nm == 0:
        return _diagonal(lam, yc, x, household)
    shape = (nm,nm)
    if any(np.shape(d[s])!=shape for s in ("Rm","Bm","Cm")):
        raise ValueError("Within-mean covariance dimensions disagree")
    if any(np.shape(d[s])!=(nc,nm) for s in ("DR","DC")):
        raise ValueError("Between-block covariance dimensions disagree")
    zero = np.zeros((nc,nm))
    def block(top_diag, off, lower):
        return np.block([[np.diag(top_diag), off], [off.T, lower]])
    kernels = {"a":block(lam,d["DR"],d["Rm"]), "b":block(np.zeros(nc),zero,d["Bm"]),
               "c":block(np.zeros(nc),d["DC"],d["Cm"]), "e":np.eye(len(y))}
    if household:
        if "Hm" not in d: raise ValueError("Shared-home covariance missing from prepared design")
        kernels["h"] = block(np.zeros(nc),zero,d["Hm"])
    for name,k in kernels.items():
        if not np.isfinite(k).all() or not np.allclose(k, k.T, rtol=1e-9, atol=2e-10):
            raise ValueError(f"Invalid observed covariance kernel {name}")
    return _dense(kernels, x, y)
