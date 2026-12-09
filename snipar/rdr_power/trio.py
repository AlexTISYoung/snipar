"""Unconstrained efficient quadratic for the complete-trio RDR model."""
import numpy as np
from scipy.linalg import cho_factor, cho_solve, LinAlgError, orth

def intercept_projection(v, fixed=None):
    """Return the restricted precision and the restricted log determinant."""
    factor, lower = cho_factor(v, lower=True, check_finite=False)
    inv = cho_solve((factor, lower), np.eye(len(v)), check_finite=False)
    if fixed is not None:
        # Drop covariates constant or redundant within the complete-trio roster.
        x = orth(fixed)
        if x.shape[1] >= len(v):
            raise ValueError("No residual degrees of freedom in the trio sample")
        wx = inv @ x
        gram = cho_factor(x.T @ wx, lower=True, check_finite=False)
        p = inv - wx @ cho_solve(gram, wx.T, check_finite=False)
        return p, 2*(np.log(factor.diagonal()).sum()+np.log(gram[0].diagonal()).sum())
    u = inv.sum(axis=1)
    n = u.sum()
    if n <= 0:
        raise LinAlgError("Intercept has nonpositive precision")
    return inv - np.outer(u, u)/n, 2*np.log(factor.diagonal()).sum()+np.log(n)


def quadratic_system(kernels, theta, *, direct_kernel=False, fixed=None):
    """Linearized REML at theta, with all three nuisance directions projected out."""
    v = sum(w*k for w,k in zip(theta,kernels))
    p, logdet = intercept_projection(v, fixed)
    pk = [p @ k if j < 3 else p for j,k in enumerate(kernels)]
    gram = np.array([[np.einsum('ij,ji->',a,b) for a in pk] for b in pk])
    if np.linalg.cond(gram) > 1e12:
        raise ValueError("The four trio RDR variance components are numerically unidentified")
    if not direct_kernel:
        return p, gram, logdet
    w = np.linalg.solve(gram, [1.,0.,0.,0.])
    a = sum(wj*kk for wj,kk in zip(w,pk)) @ p
    a = (a+a.T)/2
    sensitivity = [float(np.sum(a*k)) for k in kernels]
    fixed_response = a.sum(axis=1) if fixed is None else a @ orth(fixed)
    if not np.allclose(sensitivity,[1,0,0,0],atol=2e-7) or not np.allclose(fixed_response, 0, atol=2e-7):
        raise ValueError(f"Efficient RDR nuclear-kernel contrasts failed: {sensitivity}")
    return a, gram, sensitivity
