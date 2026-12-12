"""An additional, adjusted score on disjoint families of complete trios.

Across complete trios Q=R-C+B for a common set of realized relationships.
A raw Q score and an RDR regression can have almost the same sampling
errors. Combining them unconstrained can upweight the small empirical
projection of Q on parental sharing. Partial out 1,B,C on the between-
family support before computing the sampling covariance and weights.
"""
from collections import defaultdict
from itertools import combinations

import numpy as np
from scipy import sparse

from .quadratic import Quadratic

LABEL = "trio_trio_adjusted"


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


def adjusted_score(trios, ids, families, sibling_pairs, *, batch=128):
    """Return a unit-response quadratic and diagnostics, or a reason to omit.

    Use R, B and C from the *same* trio matrices. Zero child-sharing pairs
    participate in the intercept and the parental adjustment. Tiles bound
    temporary storage. The fitted constant on eligible entries is stored as
    a rank-one correction with exceptions on the diagonal and blocked pairs.
    """
    info = {"score": LABEL, "used": False}
    if not trios or not sibling_pairs:
        return None, {**info, "reason": "no measured sibships or complete trios"}
    lookup = {v: i for i, v in enumerate(ids)}
    mapped = np.fromiter((lookup.get(t, -1) for t in trios["ids"].astype(str)), dtype=np.int64)
    sel = np.flatnonzero(mapped >= 0)
    loc = mapped[sel]
    fam = np.asarray(families)[loc]
    _, count = np.unique(fam, return_counts=True)
    inside = int(count @ (count - 1)) // 2
    info["complete_sibling_pairs"] = inside
    if not inside:
        return None, {**info, "reason": "no measured complete-trio sibling pairs"}
    if inside == sibling_pairs:
        return None, {**info, "reason": "all measured sibling pairs are complete trios"}
    if trios.get("between_excluded", ()) is None:
        return None, {**info, "reason": "legacy design lacks the family overlap mask"}
    n = len(sel)
    remap = np.full(len(mapped), -1, dtype=np.int64)
    remap[sel] = np.arange(n)
    blocked = defaultdict(list)
    for tag in ("excluded", "between_excluded"):
        for i, j in trios.get(tag, ()):
            l, r = remap[i], remap[j]
            if l >= 0 and r >= 0:
                l, r = sorted((l, r))
                blocked[l].append(r)

    def tiles():
        col = np.arange(n)
        for lo in range(0, n, batch):
            hi = min(lo + batch, n)
            avail = fam[lo:hi, None] != fam[None, :]
            upper = col[lo:hi, None] < col[None, :]
            avail &= upper
            for row in range(lo, hi):
                if row in blocked:
                    avail[row - lo, blocked[row]] = False
            x, y = np.nonzero(avail)
            a, b = sel[lo + x], sel[y]
            data = np.empty((len(x), 4))
            data[:, 0] = 1.0
            for j, label in enumerate(("B", "C", "R"), 1):
                data[:, j] = trios[label][a, b]
            yield lo, hi, x, y, upper & ~avail, data

    # Reduce by QR before fitting nuisance coefficients, avoiding the
    # extra conditioning cost of solving squared normal equations.
    qr = np.empty((0, 4))
    pairs = 0
    for *_, z in tiles():
        pairs += len(z)
        qr = np.linalg.qr(np.vstack((qr, z)), mode="r")
    info["pairs"] = pairs
    if not pairs:
        return None, {**info, "reason": "no eligible disjoint trio pairs"}
    beta, _, rank, _ = np.linalg.lstsq(qr[:, :3], qr[:, 3], rcond=None)
    resid = qr[:, 3] - qr[:, :3] @ beta
    d = float(resid @ resid)
    info.update(nuisance_rank=int(rank), coefficients=beta.tolist(), sum_squares=d)
    if not np.isfinite(d) or d <= 1e-14 * max(1.0, qr[:, 3] @ qr[:, 3]):
        return None, {**info, "reason": "no independent between-trio variation"}
    blocks = []
    for lo, hi, x, y, bad, z in tiles():
        row = np.zeros((hi - lo, n))
        row[x, y] = z[:, 3] - z[:, 1:3] @ beta[1:]
        row[bad] = beta[0]
        blocks.append(sparse.csr_matrix(row))
    upper = sparse.vstack(blocks, format="csr")
    del blocks
    op = upper + upper.T + sparse.eye(n, format="csr") * beta[0]
    op = op.tocoo()
    out = sparse.csr_matrix((op.data / (2.0 * d), (loc[op.row], loc[op.col])),
                            shape=(len(ids), len(ids)))
    indicator = np.zeros((len(ids), 1))
    indicator[loc, 0] = 1.0
    info["used"] = True
    return Quadratic(out, indicator, np.array([[-beta[0] / (2.0 * d)]])), info
