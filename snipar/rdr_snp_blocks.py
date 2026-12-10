"""Family-block algebra for a single SNP bin in a mixed sibship sample."""
import numpy as np
from scipy import sparse

from .rdr_snp_fit import RHO, family_layout, fixed_effects, sibling_pairs, solve_gmm, submatrix


def workspace_bytes(n, fixed, sizes):
    """Bound dense arrays, sparse sibship products, pair indices and projection work."""
    within = sum(int(size)**2 for size in sizes)
    return 8 * (7 * n**2 + 20 * within + 32 * n * (fixed + 1))


def _operators(layout, n):
    _, _, codes, counts = layout
    families = sparse.csr_matrix((np.ones(n), (np.arange(n), codes)), shape=(n, len(counts)))
    shared = families @ families.T
    identity = sparse.eye(n, format="csr")
    working = (1 - RHO) * identity + RHO * shared
    diagonal = 1 / (1 - RHO)
    family_eigenvalues = 1 - RHO + RHO * counts
    adjustment = (1 / family_eigenvalues - diagonal) / counts
    precision = diagonal * identity + families @ sparse.diags(adjustment) @ families.T
    family_score = families @ sparse.diags(1 / family_eigenvalues) @ families.T
    return shared, working, precision.tocsr(), family_score.tocsr()


def _mask(q, layout, excluded):
    labels, starts, _, counts = layout
    spans = {label: slice(start, start + count) for label, start, count in zip(labels, starts, counts)}
    for block in spans.values():
        q[block, block] = 0
    pairs = {tuple(sorted((left, right))) for left, right in excluded
             if left != right and left in spans and right in spans}
    for left, right in pairs:
        a, b = spans[left], spans[right]
        q[a, b] = q[b, a] = 0
    return len(pairs)


def _sibling_score(chip, pairs):
    i, j = pairs
    n = len(chip)
    distance = 0.5 * (chip[i, i] + chip[j, j]) - chip[i, j]
    weights = 0.5 * (distance - distance.mean())
    diag = np.bincount(i, weights, n) + np.bincount(j, weights, n)
    off = sparse.coo_matrix((np.r_[weights, weights], (np.r_[i, j], np.r_[j, i])), shape=(n, n))
    return (sparse.diags(diag) - off.tocsr()).tocsr()


def _inner(a, b):
    return np.einsum("ij,ij->", a, b)


def _sparse_inner(a, b):
    if sparse.issparse(b):
        return a.multiply(b).sum()
    entries = a.tocoo()
    return entries.data @ b[entries.row, entries.col]


def estimate(y, x, family, snp_bin, order, excluded, common):
    """Return the same fit and diagnostics as the dense equations, with working trace corrections of rank 2p."""
    name, source_k, source_q = snp_bin
    sort = np.argsort(family, kind="stable")
    order = np.asarray(order)[sort]
    layout = family_layout(np.asarray(family)[sort])
    pairs = sibling_pairs(layout)
    u, residual, vp = fixed_effects(np.asarray(y)[sort], np.asarray(x)[sort])
    n, rank = u.shape
    chip = submatrix(source_k, order)
    q = submatrix(source_q, order)
    excluded_count = _mask(q, layout, excluded)
    scale = np.trace(chip) / n - np.mean(chip, dtype=float)
    if scale <= 0:
        raise ValueError("Nonpositive centered scale for a requested genetic kernel")

    shared, working, precision, home = _operators(layout, n)
    block_scores = [_sibling_score(chip, pairs), precision, home]
    # H W H = W + B C B', where H = I - U U' projects out the fixed effects.
    wu = working @ u
    basis = np.column_stack((u, wu))
    ident = np.eye(rank)
    correction = np.block([[u.T @ wu, -ident], [-ident, np.zeros_like(ident)]])
    score_basis = [precision @ (q @ (precision @ basis)), *[score @ basis for score in block_scores]]

    z = precision @ residual
    numerators = np.array([z @ (q @ z), *[residual @ (score @ residual) for score in block_scores]])
    left = precision @ q
    # For A = W^-1 Q W^-1, tr(A W A W) = tr((W^-1 Q)^2). Its raw working
    # trace with each block-diagonal score vanishes because Q excludes siblings.
    gram = np.zeros((4, 4))
    gram[0, 0] = np.einsum("ij,ji->", left, left)
    for i, score in enumerate(block_scores, 1):
        weighted = (working @ score @ working).tocsr()
        for j in range(1, i + 1):
            gram[i, j] = _sparse_inner(weighted, block_scores[j - 1])
    reduced = [correction @ (basis.T @ item) for item in score_basis]
    weighted_basis = [working @ item for item in score_basis]
    for i, item in enumerate(score_basis):
        for j in range(i + 1):
            gram[i, j] += 2 * _inner(item @ correction, weighted_basis[j])
            gram[i, j] += np.einsum("ij,ji->", reduced[i], reduced[j])
            gram[j, i] = gram[i, j]

    between = precision @ np.ascontiguousarray(left.T)
    response = np.zeros((4, 3))
    response[0, 0] = _inner(between, chip)
    del between, left, q
    for i, score in enumerate(block_scores, 1):
        response[i] = [_sparse_inner(score, chip), score.diagonal().sum(), _sparse_inner(score, shared)]
    for j, ku in enumerate((chip @ u, u, shared @ u)):
        compressed_kernel = u.T @ ku
        for i, item in enumerate(score_basis):
            score_u = item[:, :rank]
            response[i, j] += _inner(u.T @ score_u, compressed_kernel) - 2 * _inner(score_u, ku)
    response[:, 0] /= scale

    active = np.diag(gram) > 0
    kernel_names = ["snp:" + name, "individual_residual", "sibship"]
    score_names = ["between:" + name, "sibling:" + name, *kernel_names[1:]]
    variances, qc = solve_gmm(gram[np.ix_(active, active)], response[active], numerators[active])
    h = {kernel_names[0]: variances[0] / vp, "snp_sum": variances[0] / vp}
    if common:
        h["common_snp"] = sum(h["snp:" + label] for label in common)
    qc.update(n=n, vp=vp, families=len(layout[0]), sibling_pairs=pairs.shape[1],
              excluded_distinct_family_pairs=excluded_count, covariate_rank=rank,
              scales={kernel_names[0]: scale}, score_names=score_names, kernel_names=kernel_names,
              zero_score_directions=[score_names[i] for i in np.flatnonzero(~active)],
              numerators=numerators.tolist(), response=response.tolist(), working_gram=gram.tolist(),
              variance_components=dict(zip(kernel_names, variances)), equation_evaluation="family_blocks")
    return h, qc
