"""Observed IBD and orthonormal restricted designs for joint family REML."""
from collections import defaultdict
import json
from pathlib import Path

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.csgraph import connected_components

from snipar import rdr_inputs

from . import rdr_ibd as ibd


def families(pedigree, typed_ids):
    typed = set(typed_ids)
    seen, homes = set(), {}
    fields = ["family_id", "child_id", "mother_id", "father_id", "block_id"]
    for row in rdr_inputs.pedigree_rows(pedigree):
        home, child, mother, father, block = (row[k] for k in fields)
        if child in seen or child in ibd.MISSING or home in ibd.MISSING or block in ibd.MISSING:
            raise ValueError(
                "Distinct child IDs, full-sibship IDs and dependency block IDs are required"
            )
        if child in (mother, father) or (mother == father and mother not in ibd.MISSING):
            raise ValueError("Invalid parent identities")
        seen.add(child)
        parents = tuple(
            ("unknown", home, side) if x in ibd.MISSING else x
            for side, x in enumerate((mother, father))
        )
        if home not in homes:
            homes[home] = (parents, block, [])
        if homes[home][:2] != (parents, block):
            raise ValueError(f"Inconsistent nuclear pedigree records in {home}")
        if child in typed:
            homes[home][2].append(child)
    return {
        name: h
        for name, h in homes.items()
        if h[2] and (len(h[2]) > 1 or any(p in typed for p in h[0]))
    }


_OUTCOME_MISSING = frozenset({"", ".", "NA", "N/A", "nan", "NaN", "NAN"})


def _parse_outcome_value(raw):
    if raw in _OUTCOME_MISSING:
        return np.nan
    val = float(raw)
    if not np.isfinite(val):
        raise ValueError(f"Expected a finite phenotype or covariate value, got {raw!r}")
    return val


def read_outcome(path, trait, covariates, **options):
    data = {}
    for r in rdr_inputs.outcome_records(path, trait, covariates, **options):
        who = r["id"]
        if who in data:
            raise ValueError(f"Duplicate outcome ID {who}")
        data[who] = np.array(
            [_parse_outcome_value(r[k]) for k in (trait, *covariates)],
            dtype=float,
        )
    return data


def mean_contrasts(missing):
    """Compute the left null space separately in each missing-parent component."""
    n = missing.shape[0]
    out = []
    complete = np.flatnonzero(missing.getnnz(axis=1) == 0)
    if len(complete):
        out.append(sparse.eye(n, format="csr")[complete])
    inc = np.flatnonzero(missing.getnnz(axis=1))
    if len(inc):
        u = missing[inc]
        _, groups = connected_components(u @ u.T, directed=False)
        for j in np.unique(groups):
            use = inc[groups == j]
            if len(use) < 2:
                continue
            block = missing[use]
            sub = block[:, np.unique(block.indices)].toarray()
            null = linalg.null_space(sub.T).T
            if len(null):
                out.append(sparse.csr_matrix(null) @ sparse.eye(n, format="csr")[use])
    return sparse.vstack(out, format="csr") if out else sparse.csr_matrix((0, n))


def prepare(kin, kin_ids, homes, outcomes, dest):
    dest = Path(dest)
    lookup = {k: j for j, k in enumerate(kin_ids)}
    if len(lookup) != len(kin_ids) or kin.shape != (len(kin_ids), len(kin_ids)):
        raise ValueError("IBD IDs must be distinct and aligned to a square kernel")
    kids, labels, blocks, parents, sizes = [], [], [], [], []
    for name, (pp, block, offspring) in sorted(homes.items()):
        keep = sorted(s for s in offspring if s in outcomes and np.isfinite(outcomes[s]).all())
        if keep:
            kids.extend(keep)
            labels.extend([name] * len(keep))
            blocks.extend([block] * len(keep))
            sizes.append(len(keep))
            parents.append(pp)
    if not kids:
        raise ValueError("Empty complete-case phenotype roster")
    n = len(kids)
    nh = len(sizes)
    size = np.array(sizes)
    members = np.array([lookup[s] for s in kids])
    who = np.repeat(np.arange(nh), size)
    H = sparse.csr_matrix((1 / np.sqrt(size[who]), (who, np.arange(n))), shape=(nh, n))
    T = sparse.block_diag([sparse.csr_matrix(linalg.helmert(k)) for k in sizes], format="csr")
    # Phi is the normalized home-mean midparent feature, separately for typed
    # and missing parents. Only incidence, never a genome, is used for the latter.
    missing_ids = {}
    r0 = []
    c0 = []
    r1 = []
    c1 = []
    for h, pp in enumerate(parents):
        for p in pp:
            if p in lookup:
                r1.append(h)
                c1.append(lookup[p])
            else:
                r0.append(h)
                c0.append(missing_ids.setdefault(p, len(missing_ids)))

    def incidence(rr, cc, ncol):
        rr = np.asarray(rr, dtype=int)
        return sparse.csr_matrix((np.sqrt(size[rr]) / 2, (rr, cc)), shape=(nh, ncol))

    untyped = incidence(r0, c0, len(missing_ids))
    typed = incidence(r1, c1, len(lookup))
    L = mean_contrasts(untyped)
    H = (L @ H).tocsr()
    M = (L @ typed).tocsr()
    if L.shape[0] and np.max(np.abs((L @ untyped).data), initial=0) > 1e-9:
        raise ArithmeticError("Incomplete parental cancellation")
    if T.shape[0] + H.shape[0] < 2:
        raise ValueError("Insufficient observed segregation contrasts")
    # E diagonalizes only the within-home contrast part. The mixed blocks
    # remain intact, including covariance between different family types.
    R = kin[members][:, members]
    A = (T @ R @ T.T).toarray(order="F")
    lam, E = (
        linalg.eigh(A, driver="evd", overwrite_a=True, check_finite=False)
        if len(A)
        else (np.zeros(0), np.zeros((0, 0)))
    )
    del A
    GM = (kin[members] @ M.T).tocsr()
    Rm = (H @ R @ H.T).toarray()
    cm = (H @ GM).toarray()
    Bm = (M @ kin @ M.T).toarray()
    DR = E.T @ (T @ R @ H.T).toarray()
    DC = E.T @ (T @ GM).toarray()
    data = np.asarray([outcomes[i] for i in kids])
    X = np.column_stack((np.ones(n), data[:, 1:]))
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise ValueError("Collinear covariates on the reference roster")
    # Center within homes before Helmert multiplication. This is algebraically
    # identical and makes home-constant covariates vanish exactly.
    first = np.repeat(np.r_[0, np.cumsum(size)[:-1]], size)
    Xc = E.T @ (T @ (X - X[first]))
    Xm = H @ X
    # Drop unobservable fixed-effect directions, preserving their column space.
    xp = np.vstack((Xc, Xm))
    _, r, piv = linalg.qr(xp, mode="economic", pivoting=True)
    rank = np.count_nonzero(np.abs(np.diag(r)) > 1e-10 * max(1.0, np.linalg.norm(X, ord="fro")))
    select = sorted(piv[:rank])
    Xc = Xc[:, select]
    Xm = Xm[:, select]
    dest.mkdir(parents=True, exist_ok=True)
    Hm = (L @ sparse.diags(size, dtype=float) @ L.T).toarray()
    np.savez(
        dest / "design.npz", lam=lam, DR=DR, DC=DC, Rm=Rm, Bm=Bm, Cm=cm + cm.T, Hm=Hm, Xc=Xc, Xm=Xm
    )
    np.save(dest / "eigenvectors.npy", E)
    np.save(dest / "measured_ids.npy", np.asarray(kids))
    sparse.save_npz(dest / "contrast_map.npz", T)
    sparse.save_npz(dest / "mean_map.npz", H)
    eligible = np.array(sorted({i for _, _, offspring in homes.values() for i in offspring}))
    np.savez(
        dest / "roster.npz",
        blocks=np.asarray(blocks),
        families=np.asarray(labels),
        X=X,
        eligible=eligible,
    )
    counts = np.fromiter((sum(p in lookup for p in pp) for pp in parents), int)
    report = dict(
        reference_n=n,
        homes=nh,
        sib_pairs=int((size * (size - 1) // 2).sum()),
        typed_parents={
            str(k): dict(
                homes=int(sum(counts == k)),
                children=int(size[counts == k].sum()),
                measured_singletons=int(sum((counts == k) & (size == 1))),
            )
            for k in range(3)
        },
        within_contrasts=T.shape[0],
        retained_home_means=H.shape[0],
        fixed_rank=int(rank),
        restricted_dimension=int(len(xp) - rank),
        missing_parent_rank=nh - L.shape[0],
    )
    (dest / "metadata.json").write_text(json.dumps(report, indent=2) + "\n")
    return report
