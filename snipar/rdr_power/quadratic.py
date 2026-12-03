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


def weighting(gram, rho, h, subset):
    """Minimum working variance with sum of the component weights equal to one."""
    v=(1-rho)**2*gram[0]+2*rho*(1-rho)*gram[1]+rho**2*gram[2]
    s=np.asarray(subset)
    cov=v[np.ix_(s,s)]-h*(v[s,-1,None]+v[-1,s][None,:])+h*h*v[-1,-1]
    return covariance_weights(cov)


def covariance_weights(cov):
    sd=np.sqrt(np.diag(cov))
    if not (np.isfinite(sd).all() and np.min(sd)>0):
        raise ValueError("one or more channels have no measured information")
    c=cov/np.outer(sd,sd)
    u=np.linalg.pinv(c,hermitian=True,rcond=1e-9)@(1/sd)/sd
    return u/u.sum()
