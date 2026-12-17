"""Pooled GRDR from ordered sparse observations, without six pair matrices.

Unprojected between-family scores have disjoint support at the family level.
Accumulate their three trace products and their actions on fixed covariates
while reading the signed and raw sharing of each pair once. A separate
sibling contrast matrix is sufficient for the likelihood. Parent-only and
singleton observations do not require rows in that matrix.
"""
from dataclasses import dataclass
from itertools import islice
from pathlib import Path
import sqlite3

import numpy as np
from numba import njit
from scipy import sparse

from .. import rdr_blocks
from . import contrast, contrast_plan
from . import projected_gram as gram
from .quadratic import Quadratic

BATCH = 32768


def _read(path):
    db = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)
    db.execute("PRAGMA temp_store=FILE")
    return db


def _monotone(db):
    """Legacy writers may append the upper triangle in arbitrary order.

    Checking only the beginning or each fetch independently is insufficient.
    Stop at the first inversion. No scan is needed on a current design.
    """
    previous = -1
    cursor = db.execute("SELECT edge FROM cross_pairs ORDER BY rowid")
    while True:
        keys = np.fromiter((row[0] for row in islice(cursor, BATCH)), dtype=np.int64)
        if not len(keys):
            return True
        if keys[0] < previous or np.any(keys[1:] < keys[:-1]):
            return False
        previous = keys[-1]


def _ordered(db, canonical):
    """Deliver complete family dyads, even in a large old block dyad.

    New caches group family pairs. Older ones group block pairs and order
    children within a block. Usually a small in-memory buffer suffices. A
    very large block pair is instead sorted by SQLite in a bounded rowid
    range. Its family pairs can then safely straddle a batch boundary.
    """
    if canonical:
        cursor = db.execute("SELECT i,j,channel,q,r FROM cross_pairs ORDER BY rowid")
        while rows := cursor.fetchmany(BATCH):
            yield np.asarray(rows).T, True
        return

    def spill(first=None, last=None):
        # Use the unordered family pair as key. A legacy writer may have
        # sorted the child indices even when family indices run the other way.
        where = "" if first is None else " WHERE p.rowid BETWEEN ? AND ?"
        params = () if first is None else (first, last)
        query = db.execute(
            """SELECT p.i,p.j,p.channel,p.q,p.r
            FROM cross_pairs p JOIN people a ON p.i=a.person JOIN people b ON p.j=b.person
            """
            + where
            + " ORDER BY min(a.family,b.family),max(a.family,b.family),p.i,p.j",
            params,
        )
        while group := query.fetchmany(BATCH):
            yield np.asarray(group).T, True

    if not _monotone(db):
        # No rowid interval is guaranteed to contain a complete pedigree
        # pair. Sort all family pairs on disk without changing the source.
        yield from spill()
        return
    cursor = db.execute("SELECT rowid,i,j,channel,q,r,edge FROM cross_pairs ORDER BY rowid")
    carry = []
    overflow = None
    while group := cursor.fetchmany(BATCH):
        if overflow is not None:
            first, last, edge = overflow
            i = 0
            while i < len(group) and group[i][-1] == edge:
                last = group[i][0]
                i += 1
            if i == len(group):
                overflow = first, last, edge
                continue
            yield from spill(first, last)
            overflow = None
            group = group[i:]
        rows = carry + group
        split = len(rows) - 1
        edge = rows[split][-1]
        while split and rows[split - 1][-1] == edge:
            split -= 1
        carry = rows[split:]
        if split:
            yield np.asarray(rows[:split]).T[1:6], False
        if len(carry) >= 2 * BATCH:
            overflow = carry[0][0], carry[-1][0], edge
            carry = []
    if overflow is not None:
        yield from spill(*overflow[:2])
    elif carry:
        yield np.asarray(carry).T[1:6], False


def _batches(db, metadata, index, home):
    canonical = metadata.get("cross_order") == rdr_blocks.ORDER
    batches = (
        ((row, True) for row in rdr_blocks.blocks(db, metadata))
        if rdr_blocks.is_packed(metadata)
        else _ordered(db, canonical)
    )
    for (a, b, channel, q, r), sorted_dyads in batches:
        i, j = index[a.astype(int)], index[b.astype(int)]
        take = np.flatnonzero((i >= 0) & (j >= 0))
        if not len(take):
            continue
        if not canonical:
            flipped = take[home[i[take]] > home[j[take]]]
            i[flipped], j[flipped] = j[flipped], i[flipped]
        if not sorted_dyads:
            take = take[np.lexsort((home[j[take]], home[i[take]]))]
        yield i[take], j[take], channel[take].astype(np.int64), q[take], r[take]


@njit(cache=True)
def _observe(i, j, channel, q, r, home, stats, seen, sums, block, variables, actions):
    # Work with unnormalized, symmetric Q. For J=FF', our three traces
    # are ||Q||^2, ||QF||^2 and ||F'QF||^2. Update squares incrementally,
    # including family pairs that straddle the SQL read boundary.
    for a in range(len(i)):
        l, h = i[a], j[a]
        v, c = q[a], channel[a]
        if c < 1 or c > 6 or home[l] == home[h]:
            raise ValueError("Invalid between-family channel or same-family pair")
        key = home[l] * len(home) + home[h]
        if key != block[0]:
            block[0], block[1], block[2] = key, 0.0, c
        if c != block[2]:
            raise ValueError("One family pair assigned to different channels")
        stats[c, 0] += 1.0
        stats[c, 1] += v * r[a]
        stats[c, 2] += v * v
        stats[c, 4] += v * (2 * block[1] + v)
        block[1] += v
        for child in (l, h):
            if seen[child] != key:
                sums[child], seen[child] = 0.0, key
            stats[c, 3] += v * (2 * sums[child] + v)
            sums[child] += v
        for col in range(variables.shape[1]):
            actions[c, l, col] += v * variables[h, col]
            actions[c, h, col] += v * variables[l, col]


@njit(cache=True)
def _add_kinship(i, j, r, ptr, indices, val, kin):
    # i,j are unique off-diagonal observations. T has no singleton columns.
    for k in range(len(i)):
        if r[k] == 0.0:
            continue
        a, b = i[k], j[k]
        for p in range(ptr[a], ptr[a + 1]):
            for s in range(ptr[b], ptr[b + 1]):
                x, y = indices[p], indices[s]
                w = r[k] * val[p] * val[s]
                kin[x, y] += w
                kin[y, x] += w


@njit(cache=True)
def _add_signed(i, j, channel, q, ptr, indices, val, projected):
    # An off-diagonal family block receives one channel. The lower triangle
    # stores T Q T' entries and the upper triangle stores their channel.
    for k in range(len(i)):
        a, b = i[k], j[k]
        for p in range(ptr[a], ptr[a + 1]):
            for s in range(ptr[b], ptr[b + 1]):
                x, y = indices[p], indices[s]
                if x > y:
                    x, y = y, x
                if x == y or (projected[x, y] and projected[x, y] != channel[k]):
                    raise ValueError("Inconsistent sibling contrast labels")
                projected[x, y] = channel[k]
                projected[y, x] += q[k] * val[p] * val[s]


@njit(cache=True)
def _contrast_traces(start, slab, signed, traces):
    for row in range(len(slab)):
        i = start + row
        for j in range(i):
            channel = int(signed[j, i])
            if channel:
                traces[channel] += slab[row, j] * signed[i, j]


def _external(grm, ids, t, si, sj, sib, *, use_sparse=False):
    kin, lookup = grm
    if any(k not in lookup for k in ids):
        raise ValueError("Observed GRM lacks eligible offspring")
    order = np.array([lookup[k] for k in ids])
    if len(si):
        a, b = order[si], order[sj]
        raw = np.asarray(kin[a, b]).ravel()
        diag = kin.diagonal()
        minus = raw - 0.5 * (diag[a] + diag[b]) + 1.0
        if not (
            np.allclose(raw, sib[:, 2], atol=2.0e-6, rtol=0.0)
            and np.allclose(minus, sib[:, 3], atol=2.0e-6, rtol=0.0)
        ):
            raise ValueError("Sibling IBD or autozygosity disagrees between the GRM and SQLite design")
    # Reindex the short rows of T, leaving the large input CSR untouched.
    d = t.shape[0]
    wide = sparse.csr_matrix((t.data, order[t.indices], t.indptr), shape=(d, kin.shape[0]))
    right = wide.T.tocsr()
    if use_sparse:
        return ((wide @ kin) @ right).tocsr()
    reduced = np.empty((d, d), dtype=float, order="F")
    for i in range(0, d, 128):
        reduced[i : i + 128] = ((wide[i : i + 128] @ kin) @ right).toarray()
    return reduced


def _cached(db, index, t, columns, si, sj, sib, count, *, parts=None):
    """Initialize within-family sharing and raw-only cross-family pairs."""
    diag = np.empty(t.shape[1])
    diag.fill(np.nan)
    for i, f in db.execute("SELECT person,f FROM self_relatedness"):
        if index[i] >= 0:
            diag[index[i]] = 1.0 + f
    if not np.all(np.isfinite(diag)) or not np.allclose(
        sib[:, 2] - 0.5 * (diag[si] + diag[sj]) + 1.0, sib[:, 3], atol=2.0e-6, rtol=0.0
    ):
        raise ValueError("Missing or inconsistent self-relatedness in the sibling design")
    within = sparse.csr_matrix((sib[:, 2], (si, sj)), shape=(len(diag),) * 2)
    k = within + within.T + sparse.diags(diag)
    reduced = (t @ k @ t.T).tocsr()
    if parts is None:
        reduced = reduced.toarray(order="F")
    cursor = db.execute("SELECT i,j,r FROM contrast_extra")
    seen = 0
    while vals := cursor.fetchmany(BATCH):
        a, b, r = np.asarray(vals).T
        i, j = index[a.astype(int)], index[b.astype(int)]
        use = (i >= 0) & (j >= 0)
        if parts is None:
            _add_kinship(i[use], j[use], r[use], *columns, reduced)
        else:
            parts.add(i[use], j[use], r[use])
        seen += len(i)
    if seen != count:
        raise ValueError("Incomplete sibling contrast cache. Rebuild the design")
    return reduced


def sibling_kinship(path, design, edges, valid):
    """Recover only K needed for sibling contrasts of explicit origin scores.

    Use the ordinary Q table and its raw-only complement exactly once.
    Origin cancellation rows belong to the latter. This sparse matrix is
    incomplete outside measured sibships and must never be used for fitted
    IBD weights or for a joint marker analysis.
    """
    from .lanczos import SparseContrasts

    n = int(valid.sum())
    index = np.full(len(valid), -1, dtype=int)
    index[valid] = np.arange(n)
    left, right = edges["sib"][:, :2].astype(int).T
    keep = valid[left] & valid[right]
    si, sj = index[left[keep]], index[right[keep]]
    identity = sparse.eye(n, format="csr")
    parts = SparseContrasts(identity)
    parts.use[:] = False
    parts.use[si] = parts.use[sj] = True
    with _read(path) as db:
        k = _cached(db, index, identity, None, si, sj, edges["sib"][keep],
                    design.metadata["contrast_extra_pairs"], parts=parts)
    for first in range(0, len(edges["i"]), BATCH):
        sl = slice(first, first + BATCH)
        i, j = index[edges["i"][sl]], index[edges["j"][sl]]
        use = (i >= 0) & (j >= 0)
        parts.add(i[use], j[use], edges["r"][sl][use])
    return k + parts.release(0), dict(zip(np.asarray(design.ids)[valid], range(n)))


def _overlap(others, f, home):
    # Only complete-trio matrices have entries outside a nuclear family.
    # The global GLS corrections of other components are applied separately.
    result = {}
    for k in (8, 10, 11):
        if k not in others:
            continue
        a = others[k].matrix
        af = (a @ f).tocsr()
        active = np.flatnonzero(np.diff(a.indptr))
        covered = np.zeros(f.shape[1], dtype=bool)
        covered[home[active]] = True
        result[k] = (covered[home], a, af, (f.T @ af).tocsr())
    return result


def _trio_terms(overlap, cross, i, j, q, channel, home, measured=None):
    for key, (selected, a, af, faf) in overlap.items():
        hit = np.flatnonzero(selected[i] & selected[j])
        if not len(hit):
            continue
        l, r = i[hit], j[hit]
        u, v = home[l], home[r]
        # The form is symmetric. Use both entries to preserve roundoff.
        for axis, (M, x, y, z, w) in enumerate(((a, l, r, r, l), (af, l, v, r, u), (faf, u, v, v, u))):
            left, right = np.asarray(M[x, y]).ravel(), np.asarray(M[z, w]).ravel()
            if measured is not None:
                measured.add_trio(key, axis, u, v, q[hit], left, right)
            raw = left + right
            cross[axis, :, key] += np.bincount(channel[hit], q[hit] * raw, minlength=7)


def _diagonal_result(t, y, reduced, other, channels, available, blocks=None):
    """An already diagonal contrast covariance needs no eigenvectors.

    Off-home signed scores have no diagonal in this basis. Project the
    remaining scores and their low-rank corrections before taking diagonals.
    This shortcut applies only when no projected covariate remains.
    """
    lam = reduced.diagonal()
    if len(lam) < 2 or np.ptp(lam) < 1e-12 * max(1., np.max(np.abs(lam))):
        return None
    fit, c = contrast.fit_rotated(lam, t @ y)
    if blocks is not None:
        blocks.spectral(t,None,c)
    traces = dict.fromkeys(channels, 0.)
    for k, op in other.items():
        a = (t @ op.matrix @ t.T).diagonal()
        if op.basis is not None:
            b = t @ op.basis
            a += np.sum((b @ op.correction) * b, axis=1)
        traces[k] = a @ c
    return dict(a=float(fit["theta"][0]), e=float(fit["theta"][1]),
                trace_self=float(c @ c), traces=np.array([traces[k] for k in available]),
                rank=0, dim=len(c), score_norm=fit["score_norm"], method="exact_diagonal")


def _contrast_result(
    t, x, y, lifted, reduced, other, channels, available, den, fixed_pilot=None, retain_influence=False,
    *, fixed_basis=None, blocks=None
):
    if reduced.shape[0] < 2:
        return None
    if sparse.issparse(reduced):
        reduced = reduced.toarray(order="F")
    modes = contrast.projected_error_modes(reduced, t, x - x.mean(axis=0), fixed_basis=fixed_basis)
    if modes is None:
        return None
    lam, basis, rank = modes
    fit, c = contrast.fit_modes(t, y, lam, basis)
    if blocks is not None:
        blocks.spectral(t,basis,c)
    coeffs = [c]
    if fixed_pilot is not None:
        coeffs.append(contrast.pilot_slope(lam, fixed_pilot))
    raw = np.zeros((len(coeffs), 7))
    # Only a band of rows of the fitted contrast derivative is needed.
    # Discard this band immediately after accumulating its six inner products.
    if channels and hasattr(lifted, "matrix"):
        # Sparse channels contain both triangles, unlike the dense format.
        for channel in channels:
            a = lifted.matrix(channel)
            for start in range(0, len(c), 96):
                sl = slice(start, start + 96)
                u = basis[:, sl]
                value = np.sum(u * (a @ u), axis=0)
                for k, coeff in enumerate(coeffs):
                    raw[k, channel] += 0.5 * (value @ coeff[sl])
    elif len(channels):
        for start in range(0, len(basis), 192):
            for j, coeff in enumerate(coeffs):
                slab = (basis[start : start + 192] * coeff) @ basis.T
                _contrast_traces(start, slab, lifted, raw[j])
    traces = {}
    for j in channels:
        traces[j] = raw[:, j] / den[j]
    for j, op in other.items():
        # Compute these products on the smaller contrast space. The off-
        # diagonal trios mostly have no measured sibling in the analysis.
        a = (t @ op.matrix @ t.T).tocsr()
        b = t @ op.basis if op.basis is not None else None
        traces[j] = np.zeros(len(coeffs))
        for start in range(0, len(c), 96):
            sl = slice(start, start + 96)
            u = basis[:, sl]
            value = np.sum(u * (a @ u), axis=0)
            if b is not None:
                z = b.T @ u
                value += np.sum(z * (op.correction @ z), axis=0)
            for k, coeff in enumerate(coeffs):
                traces[j][k] += value @ coeff[sl]
    by_component = np.column_stack([traces[j] for j in available])
    result = dict(
        a=float(fit["theta"][0]),
        e=float(fit["theta"][1]),
        trace_self=float(c @ c),
        traces=by_component[0],
        rank=rank,
        dim=len(c),
        score_norm=fit["score_norm"],
    )
    if retain_influence:
        from .working_ibd import ContrastInfluence

        result["influence"] = ContrastInfluence(t, basis, c)
    if fixed_pilot is not None:
        from .working_ibd import ContrastInfluence

        pilot = coeffs[1]
        result["fixed_pilot"] = dict(
            trace_self=float(pilot @ pilot),
            traces=by_component[1],
            influence=ContrastInfluence(t, basis, pilot),
        )
    return result


@njit(cache=True)
def _record_anchor(out, i, j, q, channel):
    # Reuse the two triangles of the eventual fixed anchor. We cannot
    # apply weights until all six first stages and overlaps are known.
    for k in range(len(i)):
        a, b = min(i[k], j[k]), max(i[k], j[k])
        if a == b or out[b, a] != 0:
            raise ValueError("Duplicate pair or self in between-family observations")
        out[a, b] = q[k]
        out[b, a] = channel[k]


@njit(cache=True)
def _scale_anchor(out, scale):
    for i in range(len(out)):
        for j in range(i + 1, len(out)):
            v = out[i, j] * scale[int(out[j, i])]
            out[i, j] = v
            out[j, i] = v


def combine_anchor(out, weights, denominators, influence):
    """Apply the fixed weights once in the final marker anchor buffer."""
    from .bank import BASIC

    scale = np.zeros(7)
    for j in range(1, 7):
        if abs(denominators[j]) >= 1.0e-14:
            scale[j] = weights.get(BASIC[j], 0.0) / (2 * denominators[j])
    _scale_anchor(out, scale)
    w = weights.get("contrast_reml", 0.0)
    if w:
        t = influence.contrasts
        u = influence.modes
        core = (u * (w * influence.weights)) @ u.T
        for start in range(0, len(out), 192):
            sl = slice(start, start + 192)
            rows = t[:, sl].T @ core
            out[sl] += (t.T @ rows.T).T
    return out


@dataclass
class Result:
    available: list
    numerators: np.ndarray
    gram: np.ndarray
    contrast: dict | None
    diagnostics: dict
    packed: np.ndarray | None = None
    sharing_addition: object | None = None


def reduce(
    edges,
    ids,
    families,
    x,
    e,
    kernels,
    denominators,
    counts,
    si,
    sj,
    grm,
    duo_trio_denominator,
    summary,
    *,
    fixed_pilot=None,
    native_anchor=False,
    matrix_free_anchor=False,
    lanczos=None,
    binary_blocks=None,
    scores_only=False,
    sibling_differences=False,
):
    """Accumulate exact traces with the phenotype denominator in the last row.

    Kernels 1 through 6 refer to the six between-family score classes.
    Slots 8 and 10 contain the two ordinary RDR estimates. Slot 11, when
    present, contains the partial regression on disjoint complete families.
    Unlike a transmission score the contrast covariance uses *all* pairs.
    """
    n = len(ids)
    metadata = edges["metadata"]
    match = {who: i for i, who in enumerate(ids)}
    index = np.array([match.get(who, -1) for who in edges["ids"]], dtype=np.int64)
    sib = edges["sib"]
    use = (index[sib[:, 0].astype(int)] >= 0) & (index[sib[:, 1].astype(int)] >= 0)
    sib = sib[use]
    _, home, sizes = np.unique(families, return_inverse=True, return_counts=True)
    home = home.astype(np.int64, copy=False)
    if len(si) != int(sizes @ (sizes - 1)) // 2:
        raise ValueError("Incomplete measured sibling pairs. Check the pedigree or rebuild the design")
    other = {j: v for j, v in enumerate(kernels) if v is not None}
    if set(other) & set(range(1, 7)):
        raise ValueError("Expected streamed observations in place of transmission matrices")
    f, u = gram.projection(home, x if x.shape[1] > 1 else None)
    measured = None
    if sibling_differences and (scores_only or np.count_nonzero(sizes > 1) >= 2):
        from .measured import Addition, MeasuredSiblings, NoInformation

        measured = MeasuredSiblings(f, home, sizes, u, e, other)
    rank = u.shape[1]
    P = np.column_stack((u, f @ (f.T @ u)))
    variables = [P, e[:, None]]
    offsets = {}
    cols = P.shape[1] + 1
    for j, a in other.items():
        if a.basis is not None:
            width = a.basis.shape[1]
            offsets[j] = (slice(cols, cols + width), slice(cols + width, cols + 2 * width))
            variables.extend((a.basis, f @ (f.T @ a.basis)))
            cols += 2 * width
    variables = np.ascontiguousarray(np.column_stack(variables))
    act = np.zeros((7, n, cols))
    block = np.array([-1.0, 0.0, 0.0])
    seen = np.full(n, -1, dtype=np.int64)
    sums = np.zeros(n)
    stats = np.zeros((7, 5))
    overlap = _overlap(other, f, home)
    vp = len(kernels) + int(measured is not None)
    cross = np.zeros((3, 7, vp + 1))
    cached = not scores_only and grm is None and not edges.get("singleton_parent_design", False)
    if cached and metadata.get("sibling_contrast_cache") != 1:
        raise ValueError(
            "Supply --grm for a previous design, or rebuild with design --hbd "
            "to fit joint12 directly from the new cache"
        )
    # Replaying the pure sharing scores needs no sibling-contrast matrix.
    t = sparse.csr_matrix((0, n)) if scores_only else contrast.sibling_basis(families)
    d = t.shape[0]
    ct = t.T.tocsr()
    columns = ct.indptr, ct.indices, ct.data
    fixed_basis = np.empty((0,0)) if scores_only else contrast.fixed_space(t, x - x.mean(axis=0))
    upper = int(metadata.get("cross_pairs", n * n)) + int(metadata.get("contrast_extra_pairs", 0))
    plan = contrast_plan.choose(
        d, fixed_basis.shape[1], upper, 0 if grm is None else grm[0].nnz, request=lanczos
    )
    parts = None
    if plan.sparse:
        from .lanczos import SparseContrasts
        parts = SparseContrasts(t)
    lifted = np.zeros((d, d), dtype=float) if parts is None else parts
    need_pairs = (native_anchor or fixed_pilot is not None) and not matrix_free_anchor
    packed = np.zeros((n, n)) if need_pairs else None
    total = 0
    with _read(edges["stream"]) as db:
        if cached:
            reduced = _cached(
                db, index, t, columns, si, sj, sib, metadata["contrast_extra_pairs"], parts=parts
            )
        elif grm is not None and d:
            reduced = _external(grm, ids, t, si, sj, sib, use_sparse=parts is not None)
        else:
            reduced = np.empty((0, 0))
        for i, j, c, q, r in _batches(db, metadata, index, home):
            total += len(q)
            if packed is not None:
                _record_anchor(packed, i, j, q, c)
            _observe(i, j, c, q, r, home, stats, seen, sums, block, variables, act)
            if binary_blocks is not None:
                binary_blocks.observe_pairs(i,j,c,q)
            if measured is not None:
                measured.add(i, j, c, q)
            _trio_terms(overlap, cross, i, j, q, c, home, measured)
            if parts is not None:
                for chan in np.unique(c):
                    pick = c == chan
                    parts.add(i[pick], j[pick], q[pick], chan)
                if cached:
                    parts.add(i, j, r)
            elif d:
                _add_signed(i, j, c, q, *columns, lifted)
                if cached:
                    _add_kinship(i, j, r, *columns, reduced)
    del overlap
    for j in range(1, 7):
        denom = stats[j, 1]
        if j == 5:
            squared = stats[j, 2]
            summary.update(
                method=duo_trio_denominator,
                sum_qr=float(denom),
                sum_q2=float(squared),
                qr_over_q2=float(denom / squared) if squared > 0.0 else None,
            )
            if duo_trio_denominator == "q2":
                denom = squared
        if abs(denom) >= 1.0e-14:
            denominators[j] = denom
            counts[j] = round(stats[j, 0])
    channels = [j for j in range(1, 7) if denominators[j] != 0]
    available = sorted([*channels, *other])
    if not available:
        raise ValueError("No informative sibling, complete-trio or cross-family scores")
    rest = {**other, vp: Quadratic(sparse.eye(n, format="csr") / n)}
    raw = np.zeros((3, vp + 1, vp + 1))
    indices = np.ix_(list(rest), list(rest))
    sub = gram.unprojected(list(rest.values()), f)
    for i in range(3):
        raw[i][indices] = sub[i]
    numerators = {j: a.values(e) for j, a in other.items()}
    ab = {j: gram._apply(a, P) for j, a in rest.items()}
    for j in channels:
        scale = 2 * denominators[j]
        action = act[j]
        numerators[j] = e @ action[:, 2 * rank] / scale
        ab[j] = action[:, : 2 * rank] / scale
        for k, (p, jp) in offsets.items():
            op = other[k]
            corrected = op.basis @ op.correction
            by_family = f @ (f.T @ corrected)
            cross[:, j, k] += (
                gram._inner(action[:, p], corrected),
                gram._inner(action[:, p], by_family),
                gram._inner(action[:, jp], by_family),
            )
        raw[:, j, :] = raw[:, :, j] = cross[:, j, :] / scale
        raw[:, j, j] = stats[j, 2:] * np.array([2.0, 1.0, 2.0]) / (scale * scale)
    if measured is not None:
        try:
            measured_den = measured.finish(raw, ab, numerators, e, other, channels, denominators, len(kernels))
        except NoInformation:
            if scores_only:
                raise
            measured = None
        else:
            # A raw channel with a vanishing overall first stage can still
            # have centered information but lacks an overlap trace for REML.
            # The pure-score replay can use it without that trace.
            unresolved = any(denominators[k] == 0 and measured.norm[k, 0] > 1.e-11 * measured.norm[k, 2]
                             for k in range(1, 7))
            if not scores_only and unresolved:
                measured = None
            else:
                available.append(len(kernels))
    order = available + [vp]
    # Correct the raw overlap for fixed effects *jointly* with all other
    # estimates and the denominator. Remove unidentified columns as usual.
    normal = gram.project_gram(raw[:, order][:, :, order], f, u, [ab[k] for k in order])
    if binary_blocks is not None:
        binary_blocks.collect_streamed(order,rest,u,ab)
    del act, ab, variables, P
    if scores_only:
        return Result(available, np.array([numerators[k] for k in available]), normal, None,
                      dict(method="streamed_family_pairs", measured_pairs=total))
    addition = None
    if measured is not None:
        # Remove the separate comparison *before* evaluating the likelihood.
        # The main score bank, its pilots and any SNP anchor are unchanged.
        slot = available.pop()
        addition = Addition(numerators.pop(slot), measured_den, normal[:, -2, :].copy())
        take = [*range(len(available)), len(available) + 1]
        normal = normal[:, take][:, :, take]
        del measured
    if cached and parts is not None:
        reduced = reduced + parts.release(0)

    def exact():
        return _contrast_result(
            t, x, e, lifted, reduced, other, channels, available, denominators,
            fixed_pilot, native_anchor, fixed_basis=fixed_basis, blocks=binary_blocks
        )

    def iterative(settings):
        from .lanczos import evaluate
        return evaluate(t, x, e, lifted, reduced, other, channels, available, denominators,
                        settings, fixed_basis=fixed_basis, blocks=binary_blocks)

    if (plan.request == "auto" and sparse.issparse(reduced) and not fixed_basis.shape[1]
            and reduced.count_nonzero() == np.count_nonzero(reduced.diagonal())):
        estimate = _diagonal_result(t, e, reduced, other, channels, available, binary_blocks)
        decision = plan.report()
        decision.update(used="exact_diagonal" if estimate else "unidentified",
                        reason="diagonal_after_projection")
    else:
        estimate, decision = contrast_plan.solve(plan, exact, iterative)
    return Result(
        available,
        np.array([numerators[k] for k in available]),
        normal,
        estimate,
        dict(
            method="streamed_family_pairs",
            measured_pairs=total,
            batch=BATCH,
            source="design" if cached else ("external_grm" if d else "no_contrasts"),
            sibling_contrasts=d,
            contrast_solver=decision,
        ),
        packed,
        addition,
    )
