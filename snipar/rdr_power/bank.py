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
    ok=np.flatnonzero(ti>=0)
    m_ok=len(ok)
    remap=np.full(len(ti),-1,dtype=np.int64)
    remap[ok]=np.arange(m_ok)
    blocked_codes=np.empty(0,dtype=np.int64)
    if "excluded" in trio and len(trio["excluded"]):
        # Regression RDR omits observed direct-lineage comparisons.
        forbidden=np.asarray(trio["excluded"],dtype=np.int64).reshape(-1,2)
        l=remap[forbidden[:,0]]
        r=remap[forbidden[:,1]]
        keep=(l>=0)&(r>=0)&(l!=r)
        if np.any(keep):
            blocked_codes=np.unique(np.minimum(l[keep],r[keep])*m_ok+np.maximum(l[keep],r[keep]))
    from .trio_score import sparse_trio_regression
    quad,meta=sparse_trio_regression(trio,ok,ti[ok],n,blocked_codes)
    if quad is None:
        if strict: raise ValueError("No trio RDR variation conditional on parental covariates")
        kernels[8]=None
        return kernels,den,counts,(si,sj)
    kernels[8]=quad
    den[8]=meta["sum_squares"]; counts[8]=meta["pairs"]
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


# Cache order is fixed. An asymmetric pair is stored in S, D, T order.
ORIGINS = ("PP", "PM", "MP", "MM", "U")
SYMMETRIC_ORIGINS = ("PP", "mixed", "MM", "U")
SYMMETRIC_PAIRS = frozenset(("sib_sib", "duo_duo", "trio_trio"))


def origin_bank(data, ids, *, duo_trio_denominator="qr", include_trio_trio=True):
    """Raw origin moments and their response to one common additive variance.

    For two families of the same type the order of the endpoints is
    arbitrary. Sum PM and MP on each edge *before* taking norms or
    cross-products. For different types the endpoints have distinct roles.
    Unresolved intervals remain a separate score in either case.

    Each upper-triangle score is q_o / ||q_o||. Its first stage is against
    the pooled realized R, or against the complete q for the Q² duo–trio fit.
    A direction with zero response can still improve precision through its
    covariance with informative directions. A structurally empty direction is
    omitted. Returned kernels match phenotype ID order, including deletions.
    """
    if duo_trio_denominator not in {"qr", "q2"}:
        raise ValueError("duo_trio_denominator must be qr or q2")
    q_origin = np.asarray(data["q_origin"])
    if q_origin.shape != (len(data["q"]), len(ORIGINS)):
        raise ValueError("Expected one PP, PM, MP, MM and U score per cross-family row")
    lookup = {person: i for i, person in enumerate(ids)}
    mapper = np.array([lookup.get(person, -1) for person in data["ids"]], dtype=np.int32)
    left, right = mapper[data["i"]], mapper[data["j"]]
    keep = (left >= 0) & (right >= 0)
    names, kernels, responses, stages = [], [], [], {}
    n = len(ids)
    for channel in range(1, 7):
        family_type = BASIC[channel]
        if family_type == "trio_trio" and not include_trio_trio:
            continue
        rows = np.flatnonzero(keep & (data["chan"] == channel))
        if not len(rows):
            continue
        left_rows, right_rows = left[rows], right[rows]
        origin = q_origin[rows]
        pooled = data["q"][rows]
        target = pooled if family_type == "duo_trio" and duo_trio_denominator == "q2" else data["r"][rows]
        if not np.isfinite(origin).all() or not np.isfinite(target).all():
            raise ValueError(f"Nonfinite origin scores or targets in {family_type}")
        if not np.allclose(origin.sum(axis=1), pooled, rtol=1e-7, atol=1e-10):
            raise ValueError(f"Origin scores do not sum to the pooled score in {family_type}")
        order = ORIGINS
        if family_type in SYMMETRIC_PAIRS:
            # Advanced indexing above made a private copy. In particular
            # a second fit or deletion must see the original cache columns.
            origin[:, 1] += origin[:, 2]
            origin[:, 2:4] = origin[:, 3:5]
            origin = origin[:, :4]
            order = SYMMETRIC_ORIGINS
        stage = origin.T @ target
        products = origin.T @ origin
        stages[family_type] = {
            "target": "pooled_q" if target is pooled else "realized_R",
            "pooled": float(pooled @ target), "by_origin": dict(zip(order, stage.tolist())),
            "edge_rows": len(rows), "origin_order": list(order),
            "sum_qo_squared": products.diagonal().tolist(), "sum_qo_qp": products.tolist(),
        }
        for column, kind in enumerate(order):
            values = origin[:, column]
            present = values != 0
            if not present.any():
                continue
            scale = np.linalg.norm(values[present])
            upper = sparse.csr_matrix((values[present] / (2 * scale),
                                      (left_rows[present], right_rows[present])), shape=(n, n))
            names.append(f"{family_type}:{kind}")
            kernels.append(Quadratic((upper + upper.T).tocsr()))
            responses.append(float(stage[column] / scale))
    return names, kernels, np.asarray(responses), stages

def pooled_origin_combinations(labels, stages):
    """Recover each normalized pooled form from the origin rows on the same edges."""
    pos = {name: i for i, name in enumerate(labels)}
    result = {}
    for channel, stage in stages.items():
        denominator = stage["pooled"]
        if channel not in pos or abs(denominator) < 1e-14:
            continue
        pieces = []
        for origin, norm2 in zip(stage["origin_order"], stage["sum_qo_squared"]):
            if norm2 > 0:
                pieces.append((pos[f"{channel}:{origin}"], np.sqrt(norm2) / denominator))
        if pieces:
            result[pos[channel]] = pieces
    return result
