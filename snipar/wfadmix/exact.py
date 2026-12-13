"""Optional complete-transmission analysis for larger full sibships."""
import numpy as np

from .estimate import block, solve


def exact_scores(haplotypes, homologs, weights):
    """Return (child fractions, midparent fractions) or None if not fully observed.

    Input arrays are [child, parent side, marker]. 'haplotypes' contains
    nonnegative integer source codes. 'homologs' contains independently
    established physical parental homolog labels 0/1 or -1 (unresolved).
    Maternal versus paternal naming is immaterial. Parent sides and homolog
    labels must be consistent across siblings at each marker.
    """
    h, z, w = map(np.asarray, (haplotypes, homologs, weights))
    if (h.ndim != 3 or h.shape[1] != 2 or z.shape != h.shape or w.shape != (h.shape[2],)
            or not np.isin(z, [-1, 0, 1]).all() or not np.issubdtype(h.dtype, np.integer)
            or (h < 0).any() or (w < 0).any() or not np.isfinite(w).all() or not w.sum()):
        raise ValueError("Invalid source, transmission or weight array")
    h, z = h[:, :, w > 0], z[:, :, w > 0]
    if h.shape[0] < 3 or (z < 0).any():
        return None
    sides = []
    for copy in (0, 1):
        use = z == copy
        if not use.any(axis=0).all():
            return None
        ancestral = np.where(use, h, -1).max(axis=0)
        if (use & (h != ancestral)).any():
            raise ValueError("Disagreement among copies of the same parental homolog")
        sides.append(ancestral)
    # Only the sum over all four parental homologs is needed.
    w = w[w > 0]/w.sum()
    states = np.arange(h.max()+1)
    x = (h[..., None] == states).mean(axis=1)
    mid = (np.stack(sides)[..., None] == states).mean(axis=(0, 1))
    return np.einsum("nmk,m->nk", x, w), w @ mid


def compare(families, n_sources):
    """Compare certified contrasts against sibling differences on identical families.

    Each input tuple is (haplotypes, homologs, weights, y). The final
    source is the baseline. Certification must be independent of phenotype.
    """
    y, family, children, mid = [], [], [], []
    for i, (h, z, w, outcomes) in enumerate(families):
        pair = exact_scores(h, z, w)
        if pair is None:
            continue
        x, p = pair
        if (len(p) > n_sources or n_sources < 2 or len(x) != len(outcomes)
                or not np.isfinite(outcomes).all()):
            raise ValueError("Invalid outcomes or source count")
        y.extend(outcomes)
        family.extend([i]*len(x))
        children.extend(np.pad(x, ((0, 0), (0, n_sources-len(p))))[:, :-1])
        mid.extend([np.pad(p, (0, n_sources-len(p)))[:-1]]*len(x))
    if not y:
        return {"status": "no fully observed families"}
    x, p, y, f = map(np.array, (children, mid, y, family))
    return {"certified": solve([block(x-p, y, f, p)]),
            "siblings": solve([block(x, y, f, np.empty((len(y), 0)), sibling=True)])}
