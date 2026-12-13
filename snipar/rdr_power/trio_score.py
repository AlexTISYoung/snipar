"""An additional, adjusted score on disjoint families of complete trios.

Across complete trios Q=R-C+B for a common set of realized relationships.
A raw Q score and an RDR regression can have almost the same sampling
errors. Combining them unconstrained can upweight the small empirical
projection of Q on parental sharing. Partial out 1,B,C on the between-
family support before computing the sampling covariance and weights.
"""
from collections import defaultdict
from itertools import combinations
import math

import numpy as np
from scipy import sparse

from .quadratic import Quadratic

LABEL = "trio_trio_adjusted"
DISJOINT = "trio_trio_disjoint"


def _upper_nonzeros(mat, sel, m, blocked_codes):
    if sparse.issparse(mat):
        # Multiple contributions to one CSR coordinate must be summed
        # before assigning a single value to its pair code. Work on the
        # local slice only because deletion workers share read-only inputs.
        local = mat.tocsr()[sel][:, sel]
        if not local.has_canonical_format:
            local.sum_duplicates()
        sub = sparse.triu(local, k=1, format="coo")
        sub.eliminate_zeros()
    else:
        sub = sparse.triu(sparse.coo_matrix(np.asarray(mat)[np.ix_(sel, sel)]), k=1, format="coo")
    if not sub.nnz:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=float)
    codes = sub.row.astype(np.int64) * m + sub.col.astype(np.int64)
    vals = sub.data.astype(float)
    if len(blocked_codes):
        idx = np.searchsorted(blocked_codes, codes)
        hit = (idx < len(blocked_codes)) & (blocked_codes[np.minimum(idx, len(blocked_codes) - 1)] == codes)
        codes = codes[~hit]
        vals = vals[~hit]
    return codes, vals


def sparse_trio_regression(trios, sel, loc, n_total, blocked_codes):
    """Fit R on (1, B, C) over all unblocked pairs in O(nnz + |blocked|) memory."""
    m = len(sel)
    total_pairs = m * (m - 1) // 2
    pairs = int(total_pairs - len(blocked_codes))
    if pairs <= 0:
        return None, dict(pairs=0, reason="no eligible trio pairs")
    cb, vb = _upper_nonzeros(trios["B"], sel, m, blocked_codes)
    cc, vc = _upper_nonzeros(trios["C"], sel, m, blocked_codes)
    cr, vr = _upper_nonzeros(trios["R"], sel, m, blocked_codes)
    parts = [c for c in (cb, cc, cr) if len(c)]
    active_codes = np.unique(np.concatenate(parts)) if parts else np.empty(0, dtype=np.int64)
    n_act = len(active_codes)
    z_act = np.zeros((n_act, 4), dtype=float)
    if n_act:
        z_act[:, 0] = 1.0
        for col, (codes, vals) in enumerate(((cb, vb), (cc, vc), (cr, vr)), 1):
            if len(codes):
                z_act[np.searchsorted(active_codes, codes), col] = vals
    n_zero = pairs - n_act
    if n_zero > 0:
        zero_row = np.array([[math.sqrt(n_zero), 0.0, 0.0, 0.0]], dtype=float)
        z_qr = np.vstack((z_act, zero_row)) if n_act else zero_row
    else:
        z_qr = z_act
    qr = np.linalg.qr(z_qr, mode="r")
    beta, _, rank, _ = np.linalg.lstsq(qr[:, :3], qr[:, 3], rcond=None)
    resid = qr[:, 3] - qr[:, :3] @ beta
    d = float(resid @ resid)
    meta = dict(
        pairs=pairs,
        nuisance_rank=int(rank),
        coefficients=beta.tolist(),
        sum_squares=d,
    )
    if not np.isfinite(d) or d <= 1e-14 * max(1.0, float(qr[:, 3] @ qr[:, 3])):
        return None, {**meta, "reason": "no independent trio variation"}
    scale = 2.0 * d
    rows_list = [loc]
    cols_list = [loc]
    vals_list = [np.full(m, beta[0] / scale, dtype=float)]
    if n_act:
        u_act = loc[active_codes // m]
        v_act = loc[active_codes % m]
        w_act = (z_act[:, 3] - z_act[:, 1:3] @ beta[1:]) / scale
        rows_list.extend((u_act, v_act))
        cols_list.extend((v_act, u_act))
        vals_list.extend((w_act, w_act))
    if len(blocked_codes):
        u_blk = loc[blocked_codes // m]
        v_blk = loc[blocked_codes % m]
        w_blk = np.full(len(blocked_codes), beta[0] / scale, dtype=float)
        rows_list.extend((u_blk, v_blk))
        cols_list.extend((v_blk, u_blk))
        vals_list.extend((w_blk, w_blk))
    out = sparse.csr_matrix(
        (np.concatenate(vals_list), (np.concatenate(rows_list), np.concatenate(cols_list))),
        shape=(n_total, n_total),
    )
    out.eliminate_zeros()
    indicator = np.zeros((n_total, 1), dtype=float)
    indicator[loc, 0] = 1.0
    quad = Quadratic(out, indicator, np.array([[-beta[0] / scale]], dtype=float))
    return quad, meta


def blocked_pairs(rows, lineage):
    """Return full-roster child indices of excluded *between*-family pairs.

    Each row holds the offspring's roster and trio-member indices, followed
    by both parental member indices. Expand to entire families before any
    phenotype selection. A parent or connecting child may be unmeasured.
    """
    children = defaultdict(list)
    home = {}
    member = defaultdict(set)
    for i, child, p, m in rows:
        key = tuple(sorted((p, m)))
        home[i] = key
        children[key].append(i)
        for person in (child, p, m):
            member[person].add(key)
    blocked = set()
    for i, others in lineage.items():
        for j in others:
            if i in home and j in home and home[i] != home[j]:
                blocked.add(tuple(sorted((home[i], home[j]))))
    for families in member.values():
        blocked.update(combinations(sorted(families), 2))
    return [tuple(sorted((i, j))) for f, g in sorted(blocked)
            for i in children[f] for j in children[g]]


def adjusted_score(trios, ids, families, sibling_pairs, *, batch=128, comparison_only=False):
    """Return a unit-response quadratic and diagnostics, or a reason to omit.

    Use R, B and C from the *same* trio matrices. Zero child-sharing pairs
    participate in the intercept and the parental adjustment. Tiles bound
    temporary storage. The fitted constant on eligible entries is stored as
    a rank-one correction with exceptions on the diagonal and blocked pairs.
    """
    # The primary pooled estimator avoids a near-duplicate of ordinary RDR.
    # A pure between-family estimate still needs disjoint trios when every
    # measured sibship (or none of them) has both parents genotyped.
    info = {"score": DISJOINT if comparison_only else LABEL, "used": False}
    if not trios or (not comparison_only and not sibling_pairs):
        return None, {**info, "reason": "no measured sibships or complete trios"}
    lookup = {v: i for i, v in enumerate(ids)}
    mapped = np.fromiter((lookup.get(t, -1) for t in trios["ids"].astype(str)), dtype=np.int64)
    sel = np.flatnonzero(mapped >= 0)
    loc = mapped[sel]
    fam = np.asarray(families)[loc]
    _, count = np.unique(fam, return_counts=True)
    inside = int(count @ (count - 1)) // 2
    info["complete_sibling_pairs"] = inside
    if not comparison_only and not inside:
        return None, {**info, "reason": "no measured complete-trio sibling pairs"}
    if not comparison_only and inside == sibling_pairs:
        return None, {**info, "reason": "all measured sibling pairs are complete trios"}
    if trios.get("between_excluded", ()) is None:
        return None, {**info, "reason": "legacy design lacks the family overlap mask"}
    n = len(sel)
    remap = np.full(len(mapped), -1, dtype=np.int64)
    remap[sel] = np.arange(n)
    blk = []
    # Block all within-family sibling pairs among measured complete trios.
    by_fam = defaultdict(list)
    for idx_local, f_id in enumerate(fam):
        by_fam[f_id].append(idx_local)
    for members in by_fam.values():
        if len(members) > 1:
            arr = np.sort(np.asarray(members, dtype=np.int64))
            ii, jj = np.triu_indices(len(arr), 1)
            blk.append(arr[ii] * n + arr[jj])
    for tag in ("excluded", "between_excluded"):
        raw_pairs = trios.get(tag, ())
        if raw_pairs is not None and len(raw_pairs):
            p_arr = np.asarray(raw_pairs, dtype=np.int64).reshape(-1, 2)
            l = remap[p_arr[:, 0]]
            r = remap[p_arr[:, 1]]
            keep = (l >= 0) & (r >= 0) & (l != r)
            if np.any(keep):
                lo = np.minimum(l[keep], r[keep])
                hi = np.maximum(l[keep], r[keep])
                blk.append(lo * n + hi)
    blocked_codes = np.unique(np.concatenate(blk)) if blk else np.empty(0, dtype=np.int64)
    quad, meta = sparse_trio_regression(trios, sel, loc, len(ids), blocked_codes)
    info.update({k: v for k, v in meta.items() if k != "reason"})
    if quad is None:
        reason = meta.get("reason", "no independent between-trio variation")
        if reason == "no eligible trio pairs":
            reason = "no eligible disjoint trio pairs"
        elif reason == "no independent trio variation":
            reason = "no independent between-trio variation"
        return None, {**info, "reason": reason}
    info["used"] = True
    return quad, info
