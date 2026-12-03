"""Unconstrained efficient quadratic for the complete-trio RDR model."""
import numpy as np
from scipy.linalg import cho_factor, cho_solve, LinAlgError

def intercept_projection(v):
    """Return the restricted precision and the restricted log determinant."""
    factor, lower = cho_factor(v, lower=True, check_finite=False)
    inv = cho_solve((factor, lower), np.eye(len(v)), check_finite=False)
    u = inv.sum(axis=1)
    n = u.sum()
    if n <= 0:
        raise LinAlgError("Intercept has nonpositive precision")
    return inv - np.outer(u, u)/n, 2*np.log(factor.diagonal()).sum()+np.log(n)


def quadratic_system(kernels, theta, *, direct_kernel=False):
    """Linearized REML at theta, with all three nuisance directions projected out."""
    v = sum(w*k for w,k in zip(theta,kernels))
    p, logdet = intercept_projection(v)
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
    if not np.allclose(sensitivity,[1,0,0,0],atol=2e-7) or np.max(np.abs(a.sum(axis=1))) > 2e-7:
        raise ValueError(f"Efficient RDR nuclear-kernel contrasts failed: {sensitivity}")
    return a, gram, sensitivity
