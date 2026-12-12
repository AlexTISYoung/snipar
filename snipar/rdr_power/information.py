"""Attribute increments of pooled working information using the small score Gram.

Hold the phenotype-variance pilot, sibship correlation, eligible roster and
evaluation of every kernel fixed. No refit or extra phenotype products.
"""
from itertools import permutations
import numpy as np

GROUPS = {
    "one_parent_between": {"sib_duo", "duo_duo", "duo_trio"},
    "other_between": {"sib_sib", "sib_trio", "trio_trio", "trio_trio_adjusted"},
    "sibling_contrast": {"contrast_reml"},
}


def _information(cov, selected):
    """Precision for unit responses, matching the pooled rank cutoff."""
    ix = np.asarray(selected, dtype=int)
    sigma = cov[np.ix_(ix, ix)]
    sd = np.sqrt(np.diag(sigma))
    if not np.all(np.isfinite(sd)) or np.min(sd) <= 0.0:
        raise ValueError("A score has zero or invalid variance")
    corr = sigma / np.outer(sd, sd)
    val, vec = np.linalg.eigh((corr + corr.T) * 0.5)
    limit = 1.0e-9 * val[-1]
    if val[0] < -limit:
        raise ValueError("Indefinite working correlation matrix")
    use = val > limit
    d = vec.T @ (1.0 / sd)
    if np.linalg.norm(d[~use]) > 1.0e-5 * np.linalg.norm(d):
        raise ValueError("The response is unresolved in a small-variance direction")
    ans = float(np.sum(d[use] ** 2 / val[use]))
    if not np.isfinite(ans) or ans <= 0.0:
        raise ValueError("No positive finite precision")
    return ans


def partition(cov, labels, existing, full):
    """Allocate the incremental precision by averaging over all entry orders.

    Cov is the working covariance of the component h^2 estimates at a common
    pilot including variation in their denominator. Existing methods are
    always included. Return one row per source of information, not estimates
    of heritability on selected subsets.
    """
    if not existing or not set(existing) <= set(full):
        raise ValueError("Existing components must be a nonempty subset")
    added = set(full) - set(existing)
    blocks = {k: sorted(i for i in added if labels[i] in subset) for k, subset in GROUPS.items()}
    if added != {i for ix in blocks.values() for i in ix}:
        raise ValueError("Unknown transmission component")
    blocks = {k: ix for k, ix in blocks.items() if ix}
    cache = {}

    def score(keys):
        indices = tuple(sorted([*existing, *(i for k in keys for i in blocks[k])]))
        if indices not in cache:
            cache[indices] = _information(cov, indices)
        return cache[indices]

    initial = score([])
    final = score(blocks)
    paths = {k: [] for k in blocks}
    for order in permutations(blocks):
        prev = initial
        for j, k in enumerate(order):
            after = score(order[: j + 1])
            if after < prev - 1.0e-7 * final:
                raise ValueError("Inconsistent rank cutoffs across nested score sets")
            paths[k].append(after - prev)
            prev = after
    parts = {}
    for k, ix in blocks.items():
        avg = float(np.mean(paths[k]))
        parts[k] = dict(
            components=[labels[i] for i in ix],
            added_precision=avg,
            increment_over_existing=avg / initial,
            increment_over_existing_if_first=(score([k]) - initial) / initial,
            increment_over_existing_if_last=(final - score(set(blocks) - {k})) / initial,
        )
    return dict(
        existing_precision=initial,
        joint12_precision=final,
        relative_information=final / initial,
        groups=parts,
    )


def describe(traces, pilot, labels, existing, full):
    """Return an ancillary diagnostic. An unresolved split never changes a fit."""
    sigma = 2.0 * (
        traces[:-1, :-1]
        - pilot * (traces[:-1, -1, None] + traces[-1, None, :-1])
        + pilot**2 * traces[-1, -1]
    )
    try:
        data = partition(sigma, labels, existing, full)
    except (ValueError, np.linalg.LinAlgError) as exc:
        return dict(available=False, reason=str(exc))
    return dict(
        available=True,
        pilot_h2=float(pilot),
        interpretation="Increment over existing precision, averaged over orders of entry at a shared pilot",
        **data,
    )
