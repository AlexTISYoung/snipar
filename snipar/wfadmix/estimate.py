"""Observed transmissions, with a common coefficient and family-cluster sandwich."""
from __future__ import annotations

import csv
import gzip

import numpy as np
from scipy.stats import t


def read_text(path, mode="rt"):
    return (gzip.open if str(path).endswith((".gz", ".bgz")) else open)(path, mode, newline="")


def pedigree(rows):
    """Require disjoint nuclear families and a single record per offspring."""
    if not rows:
        raise ValueError("Empty pedigree")
    owners, children, parents, pairs = {}, set(), set(), {}
    for r in rows:
        f, c, p, q = (r[k] for k in ("family", "child", "parent1", "parent2"))
        if not c or not f or c in children or (q and (not p or p == q)):
            raise ValueError("Missing family/child, duplicate child, or invalid parent pair")
        if pairs.setdefault(f, (p, q)) != (p, q):
            raise ValueError("Inconsistent parent IDs/order for full siblings")
        children.add(c)
        parents.update(i for i in (p, q) if i)
        for i in (p, q, c):
            if i and owners.setdefault(i, f) != f:
                raise ValueError("Person shared across families. Select disjoint pedigrees first.")
    if children & parents:
        raise ValueError("Overlapping generations require larger kinship clusters")
    return sorted(owners)


def demean(matrix, group):
    """Demean within arbitrary nonnegative integer cluster IDs."""
    sizes = np.bincount(group)
    return matrix - np.column_stack([np.bincount(group, weights=v)[group]
                                     for v in matrix.T]) / sizes[group, None]


def _partial(d, y, w):
    """Project out the column space even for redundant nuisance columns."""
    z = np.column_stack((d, y))
    rank = 0
    if w.shape[1]:
        coef, _, rank, _ = np.linalg.lstsq(w, z, rcond=None)
        z -= w @ coef
    return z[:, :-1], z[:, -1], int(rank)


def block(d, y, family, controls, sibling=False):
    """Build a residualized design block for one pedigree stratum."""
    if not len(y):
        return None
    if sibling:
        z = demean(np.column_stack((d, y, controls)), family)
        k = d.shape[1]
        d, y, controls = z[:, :k], z[:, k], z[:, k+1:]
    else:
        controls = np.column_stack((np.ones(len(y)), controls))
    x, v, rank = _partial(d, y, controls)
    if sibling:
        rank += np.unique(family).size
    return x, v, family, rank


def solve(blocks):
    """Fit stacked blocks using one slope vector, CR1 (G correction), t(G-1)."""
    blocks = [b for b in blocks if b is not None]
    if not blocks:
        return {"status": "no eligible observations"}
    x, v, family, ranks = zip(*blocks)
    x, v, family = np.vstack(x), np.concatenate(v), np.concatenate(family)
    _, group = np.unique(family, return_inverse=True)
    n, k = x.shape
    g = int(group.max()) + 1
    info = dict(children=n, families=g, residual_ss=np.sum(x*x, axis=0).tolist())
    if g < 2 or n <= sum(ranks) + k:
        return dict(info, status="insufficient independent data")
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    if s[-1] <= max(1e-12, s[0]*1e-10):
        return dict(info, status="rank deficient contrasts")
    beta = vt.T @ ((u.T @ v)/s)
    scores = x * (v - x @ beta)[:, None]
    sums = np.column_stack([np.bincount(group, weights=a) for a in scores.T])
    influence = ((sums @ vt.T)/(s*s)) @ vt
    cov = (g/(g-1)) * (influence.T @ influence)
    se = np.sqrt(np.maximum(0, np.diag(cov)))
    width = t.ppf(.975, g-1)*se
    info.update(status="ok", beta=beta.tolist(), se=se.tolist(), covariance=cov.tolist(),
                lower=(beta-width).tolist(), upper=(beta+width).tolist(),
                condition=float(s[0]/s[-1]))
    if g < 30 or np.any(se < 1e-12):
        info["warning"] = "Few families or degenerate variance. Intervals may be unreliable."
    return info


def design_masks(y, family, x, p1, p2, t1, controls):
    """Route complete observations once, identically for OLS and sparse GLS."""
    valid = (np.isfinite(y) & np.isfinite(x).all(axis=1)
             & np.isfinite(controls).all(axis=1))
    _, group = np.unique(family, return_inverse=True)
    counts = np.bincount(group, weights=valid)[group]
    sibs = valid & (counts >= 2)
    trio = valid & np.isfinite(p2).all(axis=1) & np.isfinite(p1).all(axis=1)
    duo = valid & ~trio & np.isfinite(p1).all(axis=1) & np.isfinite(t1).all(axis=1)
    # A family may only enter the primary estimator once. If any of its
    # required transmissions is missing, fall back to sibling differences.
    complete = np.bincount(group, weights=(trio | duo))[group] == counts
    return trio & complete, duo & complete, sibs & ~complete, sibs


def designs(y, family, x, p1, p2, t1, covariates=None):
    """Inputs in diploid units. Missing parents or gametes are NaN.

    t1 is the observed parent's transmitted *contribution* (half the
    haploid fraction for ancestry, un-doubled haploid sum for a PC).
    """
    controls = np.empty((len(y), 0)) if covariates is None else covariates
    _, family = np.unique(family, return_inverse=True)
    trio, duo, only, sibs = design_masks(y, family, x, p1, p2, t1, controls)
    tri = block(x[trio] - (p1[trio]+p2[trio])/2, y[trio], family[trio],
                np.hstack([p1[trio], p2[trio], controls[trio]]))
    du = block(t1[duo] - p1[duo]/2, y[duo], family[duo],
               np.hstack([p1[duo], controls[duo]]))
    sib = block(x[only], y[only], family[only], controls[only], sibling=True)
    all_sibs = block(x[sibs], y[sibs], family[sibs], controls[sibs], sibling=True)
    return {"pooled": [tri, du, sib], "trios": [tri], "duos": [du],
            "sibs_only": [sib], "observed_parents": [tri, du],
            "sibling_differences": [all_sibs]}


def score_rows(path):
    """A score/roster path or selected records from the native SNIPar readers."""
    if isinstance(path, list):
        return [dict(r) for r in path]
    with read_text(path) as src:
        reader = csv.DictReader(src, delimiter="\t")
        if reader.fieldnames and len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError("Duplicate score fields")
        return list(reader)


def load_scores(path, axes, baseline=None, covariates=()):
    """Parse and validate the common score table for both fitting methods."""
    axes = list(axes)
    if not axes or len(set(axes)) != len(axes) or baseline in axes:
        raise ValueError("Specify unique contrast columns and omit the baseline")
    rows = score_rows(path)
    pedigree(rows)

    def number(v):
        if v in ("", "NA", "."):
            return np.nan
        value = float(v)
        if not np.isfinite(value):
            raise ValueError("Use blank or NA for missing data")
        return value

    def get(prefix, columns):
        return np.array([[number(r[prefix+c]) for c in columns] for r in rows], float)

    data = []
    for prefix in ("x_", "p1_", "p2_", "t1_"):
        a = get(prefix, axes + ([baseline] if baseline else []))
        known = np.isfinite(a)
        if (known.any(1) != known.all(1)).any():
            raise ValueError("Incomplete component vector")
        if baseline:
            values = a[known.all(1)]
            expected = .5 if prefix == "t1_" else 1.
            if (values < 0).any() or not np.allclose(values.sum(1), expected, atol=1e-6):
                raise ValueError("Ancestry components have invalid diploid or haploid scale")
            a = a[:, :-1]
        data.append(a)
    for i, r in enumerate(rows):
        for j, label in [(1, "parent1"), (2, "parent2"), (3, "parent1")]:
            if not r[label] and np.isfinite(data[j][i]).any():
                raise ValueError("Scores for an unobserved parent are forbidden")
        if r["parent2"] and not np.isfinite(data[2][i]).all():
            # A failed trio QC cannot silently change to a duo.
            data[3][i] = np.nan
    y = get("", ["y"])[:, 0]
    f = np.unique([r["family"] for r in rows], return_inverse=True)[1]
    return rows, y, f, *data, get("", covariates)


def fit_file(path, axes, baseline=None, covariates=()):
    rows, *arrays = load_scores(path, axes, baseline, covariates)
    blocks = designs(*arrays)
    models = {name: solve(b) for name, b in blocks.items()}
    return {"axes": axes, "baseline": baseline, "covariates": list(covariates),
            "units": ("outcome per full fraction replacing " + baseline if baseline
                      else "outcome per specified diploid score unit"),
            "rows": len(rows), "models": models}
