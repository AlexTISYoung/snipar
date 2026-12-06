"""Observed quadratic kernels for the joint fit."""
import numpy as np
from scipy import sparse
from .quadratic import Quadratic

BASIC=["within","sib_sib","sib_duo","sib_trio","duo_duo","duo_trio","trio_trio","within_sum","trio_rdr"]
def bank(data, trio, ids, strict=True, *, duo_trio_denominator="qr", duo_trio_summary=None):
    if duo_trio_denominator not in {"qr", "q2"}:
        raise ValueError("duo_trio_denominator must be qr or q2")
    n=len(ids)
    ix={v:k for k,v in enumerate(ids)}
    mapper=np.array([ix.get(k,-1) for k in data["ids"]],dtype=np.int32)
    i,j=mapper[data["i"]],mapper[data["j"]]
    keep=(i>=0)&(j>=0);i,j=i[keep],j[keep]
    chan,q,r=data["chan"][keep],data["q"][keep],data["r"][keep]
    si,sj,raw,minus=data["sib"].T
    si,sj=mapper[si.astype(int)],mapper[sj.astype(int)]
    keep=(si>=0)&(sj>=0);si,sj,raw,minus=[x[keep] for x in (si,sj,raw,minus)]
    plus=2*raw-minus
    def sym(i,j,a):
        up=sparse.csr_matrix((a,(i,j)),shape=(n,n))
        return (up+up.T).tocsr()
    kernels=[None]*len(BASIC);den=np.zeros(len(BASIC));counts=np.zeros(len(BASIC),dtype='int64')
    for column,p,sign in ((0,minus,-1),(7,plus,1)):
        w=p-p.mean() if len(p) else p;d=w@w
        if d<1e-14:
            if strict: raise ValueError(f"No informative sibling pairs in channel {column}")
            kernels[column]=None
            continue
        diag=sign*.5*np.bincount(np.r_[si,sj],np.r_[w,w],minlength=n)
        mat=sym(si,sj,w*.5)+sparse.diags(diag,format="csr")
        kernels[column]=Quadratic(mat/d);den[column]=d;counts[column]=len(w)
    for column in range(1,7):
        s = chan == column
        signed = q[s]
        d = signed @ r[s]
        if BASIC[column] == "duo_trio":
            squared = signed @ signed
            if duo_trio_summary is not None:
                duo_trio_summary.update(method=duo_trio_denominator, sum_qr=float(d),
                                        sum_q2=float(squared),
                                        qr_over_q2=float(d / squared) if squared > 0 else None)
            if duo_trio_denominator == "q2":
                d = squared
        if abs(d)<1e-14:
            if strict: raise ValueError(f"No first stage for channel {column}")
            kernels[column]=None
            continue
        kernels[column]=Quadratic(sym(i[s],j[s],signed/(2*d)))
        den[column]=d;counts[column]=s.sum()
    ti=np.array([ix.get(k,-1) for k in trio["ids"].astype(str)],dtype=int) if trio is not None else np.array([],dtype=int)
    if (ti>=0).sum()<3:
        if strict: raise ValueError("Too few genotyped trios")
        kernels[8]=None
        return kernels,den,counts,(si,sj)
    ok=np.flatnonzero(ti>=0); ii,jj=np.triu_indices(len(ok),1)
    a,b=ok[ii],ok[jj]
    if "excluded" in trio and len(trio["excluded"]):
        # Regression RDR omits observed direct-lineage comparisons.
        forbidden=np.asarray(trio["excluded"],dtype=int)
        codes=np.minimum(a,b)*len(ti)+np.maximum(a,b)
        good=~np.isin(codes,forbidden[:,0]*len(ti)+forbidden[:,1])
        a,b=a[good],b[good]
    target=trio["R"][a,b].astype(float)
    nuisance=np.column_stack((np.ones(len(a)),trio["B"][a,b],trio["C"][a,b]))
    rem=target-nuisance@np.linalg.lstsq(nuisance,target,rcond=None)[0]
    d=rem@target
    if abs(d)<1e-14:
        if strict: raise ValueError("No trio RDR variation conditional on parental covariates")
        kernels[8]=None
        return kernels,den,counts,(si,sj)
    kernels[8]=Quadratic(sym(ti[a],ti[b],rem/(2*d)))
    den[8]=d; counts[8]=len(rem)
    return kernels,den,counts,(si,sj)


def embedded_kernel(local_ids, ids, mat, basis=None, correction=None):
    lookup={k:j for j,k in enumerate(ids)}; n=len(ids)
    index=np.array([lookup[str(k)] for k in local_ids])
    a=sparse.coo_matrix(mat)
    a=sparse.csr_matrix((a.data,(index[a.row],index[a.col])),shape=(n,n))
    if basis is not None:
        u=np.zeros((n,basis.shape[1]));u[index]=basis
    else: u=None
    return Quadratic(a,u,correction)


def gls_mean_kernel(ids, target_ids, matrix, u):
    mat=sparse.csr_matrix(matrix); a=np.asarray(mat.sum(axis=1)).ravel()
    basis=np.column_stack((u,a))
    correction=np.array([[a.sum(),-1],[-1,0]])
    return embedded_kernel(ids,target_ids,mat,basis,correction)
