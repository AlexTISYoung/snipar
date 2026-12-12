"""Liability-scale components from the fitted SNP and residual-IBD equations.

The observed fit and weights are unchanged. Applying one scalar conversion
to a total and another to a marker component need not give an additive
decomposition. Instead invert the estimated response of all genetic slopes
jointly. This is a local, two-baseline approximation, not a binary REML.
"""
import numpy as np

from .rdr_liability import derivatives


class SiblingResponse:
    """Accumulate tr(P A P W) in the same slabs used for the marker equations.

    W has the off-diagonal deviations of each sibling relationship from
    its baseline. All other entries are zero. We only store one value per
    sibling pair per genetic matrix, not another full-length GRM.
    """

    def __init__(self, pairs, scores, genetic):
        self.i, self.j = pairs
        self.genetic = np.empty((genetic, len(self.i)))
        self.response = np.zeros((scores, genetic))
        self.totals = np.zeros(scores)

    def slab(self, rows, kernels):
        self.keep = (self.i >= rows.start) & (self.i < rows.stop)
        self.left = self.i[self.keep] - rows.start
        self.right = self.j[self.keep]
        for k, a in enumerate(kernels[: len(self.genetic)]):
            if len(self.left):
                self.genetic[k, self.keep] = np.asarray(a[self.left, self.right]).ravel()
        self.tile = self.genetic[:, self.keep]

    def score(self, index, a):
        if not len(self.left):
            return
        values = np.asarray(a[self.left, self.right]).ravel()
        self.response[index] += 2 * (self.tile @ values)
        self.totals[index] += 2 * values.sum()

    def finish(self, scales, ibd, u=None, bu=None):
        if not len(self.i):
            return self.response
        base = self.genetic.mean(1)
        if ibd:
            base[0] = 0.5
        answer = self.response - np.outer(self.totals, base)
        # P A P = A - (A U) U' - U (A U)' + U (U' A U) U'.
        if u is not None:
            centered = self.genetic - base[:, None]
            for k, a in enumerate(bu):
                left = u @ (u.T @ a) - a
                for first in range(0, len(self.i), 65536):
                    sl = slice(first, first + 65536)
                    i, j = self.i[sl], self.j[sl]
                    delta = np.einsum("ij,ij->i", left[i], u[j]) - np.einsum("ij,ij->i", u[i], a[j])
                    answer[k] += 2 * (centered[:, sl] @ delta)
        return answer / np.asarray(scales)


def prepare(qc, params, response, paired):
    """Map observed component coefficients to residual liability units."""
    from .rdr_snp_fit import solve_gmm, reduced_system

    gram = np.asarray(qc["working_gram"])
    active = np.flatnonzero(gram.diagonal() > 0)
    matrix = np.asarray(qc["response"])[active]
    solver, _ = solve_gmm(gram[np.ix_(active, active)], matrix, np.eye(len(active)))
    genetic = list(qc["scales"])
    ng = len(genetic)
    ibd = genetic[0] == "residual_ibd"
    b, s = derivatives(params)
    local = solver[:ng] @ response[active]
    info = dict(params, sibling_response=local.tolist(), parameters=genetic.copy())
    qc["liability"] = info
    if paired:
        reduced = reduced_system(qc)
        keys = [k[4:] for k in genetic if k.startswith("snp:")]
        aux = np.vstack([reduced[t][1] for t in keys]) @ response[active, 1:]
        from scipy.linalg import block_diag

        local = block_diag(local, aux)
        info["parameters"].extend("snp_only:" + k for k in keys)
        info["snp_only_sibling_response"] = aux.tolist()
    if s is None:
        if np.max(np.abs(local)) > 1e-7:
            return
        s = b
    # Labeled coordinates include any estimate from a second, SNP-only
    # model on this roster. It has a separate response block.
    J = b * np.eye(len(local)) + (s - b) * local
    if not np.isfinite(J).all() or np.linalg.cond(J) > 1.0e9:
        info["warning"] = "Liability response is not identified"
        return
    info["inverse_response"] = np.linalg.inv(J).tolist()
    if ibd:
        u = response[0, 0] * qc["scales"]["residual_ibd"]
        info["anchor_response"] = float(b + (s - b) * u)


def heads(info, common, rare):
    """One vector in observed-component coordinates per reported quantity."""
    names = info["parameters"]
    L = np.asarray(info["inverse_response"])
    rows = dict(zip(names, L))
    snps = [k[4:] for k in names if k.startswith("snp:")]
    rows["snp_sum"] = sum(rows["snp:" + k] for k in snps)
    if "residual_ibd" in names:
        rows["total"] = rows["snp_sum"] + rows["residual_ibd"]
    if "snp_only:" + snps[0] in names:
        rows["snp_only"] = sum(rows["snp_only:" + k] for k in snps)
        rows["conditional_minus_snp_only"] = rows["snp_sum"] - rows["snp_only"]
    for title, selected in (("common", common), ("rare", rare)):
        if not selected:
            continue
        rows[title + "_snp"] = sum(rows["snp:" + k] for k in selected)
        if "snp_only" in rows:
            rows["snp_only_" + title] = sum(rows["snp_only:" + k] for k in selected)
    return rows


def fitted_directions(qc, common, rare, h, solver, denom, labels):
    """Add delta directions to the same covariance trace, using the same probes."""
    from .rdr_snp_fit import reduced_system

    info = qc.get("liability", {})
    if "inverse_response" not in info:
        return None
    linear = heads(info, common, rare)
    names = info["parameters"]
    kernels = qc["kernel_names"]
    reduced = reduced_system(qc) if "snp_only" in h else {}
    obs = np.asarray([h[k] for k in names])
    coefs = np.vstack(
        [solver[kernels.index(k)] if k in kernels else reduced[k.split(":", 1)[1]][1] for k in names]
    )
    targets = np.vstack([linear[k] for k in labels])
    return targets @ (coefs - np.outer(obs, denom)), targets @ obs


def add_intervals(rows, points, cov, info):
    se = np.sqrt(np.maximum(0.0, np.diag(cov)))
    for row, x, e in zip(rows, points, se):
        valid = np.isfinite(x)
        interval = valid and np.isfinite(e)
        row.update(
            sample_fraction=info["sample_fraction"],
            population_prevalence=info["population_prevalence"],
            prevalence_source=info["prevalence_source"],
            liability_h2=float(x) if valid else None,
            liability_se=float(e) if interval else None,
            liability_lower_95=float(x - 1.95996398454 * e) if interval else None,
            liability_upper_95=float(x + 1.95996398454 * e) if interval else None,
        )


def fitted_results(qc, rows, details, exact, transform):
    """Reuse the same linear combinations for residual IBD and SNP totals."""
    if details is None:
        return {}
    sim, points = details
    C = sim.sum(2) if exact else sim.mean(2)
    C = transform @ C @ transform.T
    if not np.isfinite(C).all() or np.min(np.diag(C)) < 0:
        raise ArithmeticError("Unstable fitted liability uncertainty. Increase --component-se-probes")
    add_intervals(rows, transform @ points, C, qc["liability"])
    return dict(liability_covariance=C.tolist())


def transform_rows(qc, rows, full, cov, common, rare):
    """Transform the observed point estimates and their joint covariance."""
    info = qc.get("liability", {})
    if "inverse_response" not in info:
        return None
    linear = heads(info, common, rare)
    keys = list(full)
    m = np.zeros((len(keys), len(keys)))
    idx = [keys.index(k) for k in info["parameters"]]
    for i, k in enumerate(keys):
        if k in linear:
            m[i, idx] = linear[k]
        elif k.startswith("ibd_") or k.startswith("total_minus_ibd_"):
            denom = info.get("anchor_response")
            if denom is None or denom <= 0:
                m[i] = np.nan
                continue
            if k.startswith("total_minus_"):
                m[i, idx] = linear["total"]
                m[i, keys.index(k[len("total_minus_") :])] = -1 / denom
            else:
                m[i, i] = 1 / denom
        else:
            raise ValueError(f"Unrecognized liability contrast {k}")
    points = m @ np.array(list(full.values()))
    # Missing sampling uncertainty of a native comparator cannot erase
    # the covariance between the independently identified marker slopes.
    valid = np.isfinite(cov)
    available = (m != 0).astype(int)
    missing = available @ (~valid).astype(int) @ available.T > 0
    result = m @ np.where(valid, cov, 0.0) @ m.T
    result[missing] = np.nan
    add_intervals(rows, points, result, info)
    return result
