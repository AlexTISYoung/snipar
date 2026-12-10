"""Fitted genome-wide IBD and shared-sibship covariance for GRDR working SEs."""
from dataclasses import dataclass
from threading import Lock
import numpy as np
from scipy import optimize, sparse
from scipy.sparse.linalg import eigsh

from .quadratic import Quadratic, inner_views


# Some supported SciPy/ARPACK builds share a process-wide Arnoldi workspace.
_arpack_lock = Lock()


class IBDCovariance:
    """Fit V = a K + b FF' + e I by residualized nonnegative covariance regression."""

    def __init__(self, kinship, families, fixed):
        n = len(families)
        self.n = n
        self.kinship = sparse.csr_matrix(kinship,dtype=float)
        if self.kinship.shape != (n,n) or not np.isfinite(self.kinship.data).all():
            raise ValueError("The observed IBD covariance must be finite and match the phenotype roster")
        asym = self.kinship-self.kinship.T
        if asym.nnz:
            if np.max(np.abs(asym.data)) > 1e-8:
                raise ValueError("Observed diploid IBD covariance must be symmetric")
            self.kinship = ((self.kinship + self.kinship.T) * .5).tocsr()
        _, family = np.unique(families,return_inverse=True)
        self.family = sparse.csr_matrix((np.ones(n),(np.arange(n),family)),shape=(n,int(family.max())+1))
        self.fixed = np.linalg.qr(fixed,mode="reduced")[0]
        if np.linalg.matrix_rank(fixed) != self.fixed.shape[1]:
            raise ValueError("Working covariance model requires an identifiable fixed-effects projection")
        kernels = [self.kinship, (self.family@self.family.T).tocsr(), sparse.eye(n,format="csr")]
        self.family_kernel = kernels[1]
        projected = [Quadratic(k).projected(self.fixed) for k in kernels]
        self.trace_gram = inner_views([(a,u,h,u) for a,u,h in projected])
        self.names = ("ibd", "sibship", "residual")
        # In a design with one measured individual per home, H and I coincide.
        self.available = [0,1,2] if self.family_kernel.nnz > n else [0,2]

    def project(self,x):
        return x - self.fixed @ (self.fixed.T @ x)

    def fit(self, outcome):
        resid = self.project(np.asarray(outcome,dtype=float))
        rhs = np.array([resid @ (self.kinship @ resid),np.sum((self.family.T@resid)**2),resid@resid])
        take = self.available
        gram = self.trace_gram[np.ix_(take,take)]
        scale = np.sqrt(np.maximum(np.diag(gram),0))
        keep = scale > 1e-10 * max(scale.max(),1.)
        take = np.array(take)[keep]
        scale = scale[keep]
        gram = self.trace_gram[np.ix_(take,take)]/np.outer(scale,scale)
        value, vectors = np.linalg.eigh((gram+gram.T)/2)
        ok = value > max(value.max(),1.)*1e-12
        root = np.sqrt(value[ok])
        design = root[:,None]*vectors[:,ok].T
        projected_rhs = (vectors[:,ok].T@(rhs[take]/scale))/root
        # Use a bounded least-squares solver that also allows rank-deficient
        # nuisance kernels. Only their fitted covariance enters the SE.
        fit = optimize.lsq_linear(design,projected_rhs,bounds=(0,np.inf),method="bvls",tol=1e-12)
        if not fit.success:
            raise ValueError("Unable to fit the IBD working covariance")
        theta = np.zeros(3)
        theta[take] = np.maximum(0,fit.x/scale)
        return theta

    def apply(self,x,theta):
        a,b,e=theta
        return a*(self.kinship@x) + b*(self.family@(self.family.T@x)) + e*x

    def ensure_psd(self,theta):
        a,b,e=theta
        if not a:
            return
        v = a*self.kinship + b*self.family_kernel + sparse.eye(self.n,format="csr")*e
        if self.n<=384:
            lower = np.linalg.eigvalsh(v.toarray())[0]
        else:
            start=np.random.default_rng(2701).normal(size=self.n)
            with _arpack_lock:
                lower=eigsh(v,k=1,which="SA",return_eigenvectors=False,tol=1e-6,v0=start)[0]
        if lower < -1e-7*max(np.abs(v.diagonal()).mean(),1e-12):
            raise ValueError("Fitted working covariance is indefinite; check the observed diploid IBD matrix")

    def metadata(self,theta):
        return dict(components=dict(zip(self.names,theta.tolist())),projected_kernel_rank=int(
            np.linalg.matrix_rank(self.trace_gram,tol=np.linalg.norm(self.trace_gram,2)*1e-12)),
            fit="nonnegative covariance regression after fixed-effect projection")


@dataclass
class ContrastInfluence:
    contrasts: object
    modes: np.ndarray
    weights: np.ndarray

    def apply(self,x):
        rotated = self.modes.T @ (self.contrasts @ x)
        weighted = self.weights * rotated if rotated.ndim == 1 else self.weights[:,None] * rotated
        return self.contrasts.T @ (self.modes @ weighted)


class RatioInfluence:
    """Apply B=P(sum_j w_j A_j - h I/n)P, including the signed contrast mode."""
    def __init__(self,model,scores,weights,h,contrast=None,contrast_weight=0.):
        self.model=model
        self.matrix=sparse.csr_matrix((model.n,model.n))
        self.small=[]
        for score,weight in zip(scores,weights,strict=True):
            if not weight:
                continue
            self.matrix=self.matrix+weight*score.matrix
            if score.basis is not None:
                self.small.append((score.basis,weight*score.correction))
        self.h_over_n=h/model.n
        if contrast_weight and contrast is None:
            raise ValueError("A nonzero contrast weight requires its fitted influence operator")
        self.contrast=contrast
        self.contrast_weight=contrast_weight

    def apply(self,x):
        z=self.model.project(x)
        out=self.matrix @ z - self.h_over_n*z
        for u,correction in self.small:
            out+=u@(correction@(u.T@z))
        if self.contrast_weight:
            out+=self.contrast_weight*self.contrast.apply(z)
        return self.model.project(out)


def model_se(model,theta,operator,phenotype_variance,probes=128,seed=87131):
    """2 tr(B V B V)/VP², exactly for small n or zero probes, Hutchinson otherwise."""
    if probes < 0 or 0 < probes < 16:
        raise ValueError("IBD SE needs at least 16 probes, or zero for an exact trace")
    exact = model.n<=384 or probes==0
    nprobe = model.n if exact else probes
    rng=np.random.default_rng(seed)
    vals=[]
    for start in range(0,nprobe,32):
        width=min(32,nprobe-start)
        if exact:
            z=np.zeros((model.n,width))
            z[start+np.arange(width),np.arange(width)] = 1.
        else:
            z=(2*rng.integers(0,2,size=(width,model.n),dtype=np.int8).T-1).astype(float)
        # Trace of (BV)^2. The squared Frobenius norm of BV would be
        # incorrect when the covariance and the influence do not commute.
        vbz=model.apply(operator.apply(z),theta)
        bvz=operator.apply(model.apply(z,theta))
        vals.extend(np.einsum("ij,ij->j",vbz,bvz))
    vals=np.asarray(vals)
    trace=vals.sum() if exact else vals.mean()
    if trace<=0:
        raise ValueError("Nonpositive IBD working trace; increase --ibd-se-probes or use zero for an exact trace")
    trace_mcse=0. if exact else vals.std(ddof=1)/np.sqrt(len(vals))
    se=np.sqrt(2*trace)/phenotype_variance
    return dict(se=float(se),trace_method="exact" if exact else "Rademacher",
                probes=0 if exact else nprobe,probe_seed=None if exact else seed,
                trace=float(trace),trace_mcse=float(trace_mcse),
                numerical_se_mcse=float(se*trace_mcse/(2*trace)))
