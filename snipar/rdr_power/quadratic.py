"""Single-phenotype genotype-based working covariances for a bank of segregation slopes.

Each normalized component estimates v_A as e' A e; low-rank corrections allow
GLS intercept projection without storing an n-by-n dense matrix. Genome and
family structure alone determine the three trace matrices returned by gram_terms.
"""
from dataclasses import dataclass
import numpy as np
from scipy import sparse


@dataclass
class Quadratic:
    matrix: sparse.csr_matrix
    basis: np.ndarray | None = None
    correction: np.ndarray | None = None

    def values(self, residuals):
        y = np.asarray(residuals, dtype=float)
        out = np.sum(y * (self.matrix @ y), axis=0)
        if self.basis is not None:
            v = self.basis.T @ y
            out += np.sum(v*(self.correction @ v), axis=0)
        return out

    def projected(self, U):
        """Represent P A P for P=I-U U', with orthonormal columns of U."""
        au=self.matrix@U
        k=U.shape[1]
        basis = np.column_stack((U,au))
        small = np.block([[U.T@au, -np.eye(k)],[-np.eye(k),np.zeros((k,k))]])
        if self.basis is not None:
            s0 = small.shape[0]; s1 = self.correction.shape[0]
            both = np.zeros((s0+s1,s0+s1))
            both[:s0,:s0], both[s0:,s0:] = small,self.correction
            small = both
            basis=np.column_stack((basis,self.basis-U@(U.T@self.basis)))
        return self.matrix,basis,small


def inner_views(views):
    """Frobenius Gram of sparse + small-rank rectangular matrices."""
    m=len(views); g=np.zeros((m,m))
    for i,(a,u,h,v) in enumerate(views):
        for j,(b,s,k,t) in enumerate(views[:i+1]):
            ss=a.multiply(b).sum()
            # <A,S K T'> + <U H V',B> + <U H V',S K T'>
            ds=np.sum((s.T @ (a@t))*k)
            sd=np.sum((u.T @ (b@v))*h)
            dd=np.trace(h.T @ (u.T@s) @ k @ (t.T@v))
            g[i,j]=g[j,i]=ss+ds+sd+dd
    return g


def gram_terms(kernels, family, X=None):
    """Traces for W=(1−rho)I+rho F F'; a final column represents VP."""
    n=len(family)
    fam=sparse.csr_matrix((np.ones(n),(np.arange(n),family)),shape=(n,max(family)+1))
    if X is None:
        u=np.ones((n,1))/np.sqrt(n)
    else:
        X=np.asarray(X,dtype=float)
        if X.ndim!=2 or len(X)!=n: raise ValueError("X must be the full n-row fixed-effects design")
        u,s,_=np.linalg.svd(X,full_matrices=False)
        u=u[:,s>np.finfo(float).eps*max(X.shape)*s.max()] if len(s) else u
    projected=[k.projected(u) for k in [*kernels,Quadratic(sparse.eye(n,format='csr')/n)]]
    views=[(a,u,h,u) for a,u,h in projected]
    g0=inner_views(views)
    views=[((a@fam).tocsr(),u,h,fam.T@u) for a,u,h in projected]
    g1=inner_views(views)
    views=[((fam.T@a).tocsr(),fam.T@u,h,v) for a,u,h,v in views]
    g2=inner_views(views)
    return np.stack((g0,g1,g2))


def weighting(gram, rho, h, subset, response=None, diagnostics=None):
    """Minimum working delta-method variance under one common slope constraint.

    response gives the derivative of every numerator with respect to additive
    variance. Existing slope-normalized scores have response 1. Raw,
    origin-specific transmission scores can have signed or zero derivatives.
    """
    v = (1-rho)**2*gram[0] + 2*rho*(1-rho)*gram[1] + rho**2*gram[2]
    subset = np.asarray(subset, dtype=int)
    if response is None:
        # Preserve the established pooled estimator and its rank-cutoff behavior.
        cov = v[np.ix_(subset, subset)] - h*(v[subset,-1,None] + v[-1,subset][None,:]) + h*h*v[-1,-1]
        return covariance_weights(cov)
    d = np.asarray(response, dtype=float)[subset]
    cross = np.outer(v[subset, -1], d)
    cov = v[np.ix_(subset, subset)] - h*(cross + cross.T) + h*h*v[-1, -1]*np.outer(d, d)
    return covariance_weights(cov, d, diagnostics)


def covariance_weights(cov, response=None, diagnostics=None):
    """Solve w' response = 1 in standardized score coordinates.

    Remove structurally empty scores and numerically unresolved covariance
    directions. A derivative assigned to a zero-variance direction cannot
    identify genetic variance from measured fluctuations in that direction.
    """
    cov = np.asarray(cov, dtype=float)
    if response is None:
        # Legacy slopes have unit derivative in their native scale.
        sd = np.sqrt(np.diag(cov))
        if not (np.isfinite(sd).all() and np.min(sd) > 0):
            raise ValueError("one or more channels have no measured information")
        c = cov / np.outer(sd, sd)
        u = np.linalg.pinv(c, hermitian=True, rcond=1e-9) @ (1/sd) / sd
        return u / u.sum()
    d = np.asarray(response, dtype=float)
    if not np.isfinite(cov).all() or not np.isfinite(d).all():
        raise ValueError("Nonfinite working covariance or first stage")
    var = np.diag(cov)
    if any(var < -np.finfo(float).eps * max(1., abs(var).max()) * len(var)):
        raise ValueError("Negative working score variance")
    keep = var > 0
    if not keep.any() or not np.any(d[keep]):
        raise ValueError("No measured first-stage information for the common additive slope")
    sd = np.sqrt(var[keep])
    scaled_response = d[keep] / sd
    corr = cov[np.ix_(keep, keep)] / np.outer(sd, sd)
    eig, vec = np.linalg.eigh((corr + corr.T) / 2)
    magnitude = max(1., eig[-1])
    if eig[0] < -1e-7 * magnitude:
        raise ValueError("Working score covariance is not positive semidefinite")
    informative = eig > magnitude * 1e-9
    if diagnostics is not None:
        diagnostics.update(score_count=len(d), positive_variance_count=int(keep.sum()),
                           covariance_rank=int(informative.sum()), relative_eigenvalue_cutoff=1e-9)
    projected = vec.T @ scaled_response
    if np.linalg.norm(projected[informative]) <= 1e-12 * np.linalg.norm(scaled_response):
        raise ValueError("Common additive slope has no measured information after rank reduction")
    z = vec[:, informative] @ (projected[informative] / eig[informative])
    normalization = scaled_response @ z
    if normalization <= np.finfo(float).tiny:
        raise ValueError("Common additive slope has no estimable working direction")
    weights = np.zeros(len(d))
    weights[keep] = z / (normalization * sd)
    return weights
