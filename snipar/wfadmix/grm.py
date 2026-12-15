"""Sparse REML and GLS for one or more within-family ancestry contrasts."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import helmert, qr
from scipy.optimize import minimize
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh
from scipy.stats import norm, t

from .estimate import design_masks, load_scores


def _design(data):
    """Return the pooled design and a sparse map from children to analysis rows."""
    rows, y, f, x, p1, p2, t1, cov = data
    tri, duo, sib, _ = design_masks(y, f, x, p1, p2, t1, cov)
    # Contiguous sibling groups allow one Helmert block per family.
    s = np.flatnonzero(sib)
    s = s[np.argsort(f[s], kind="stable")]
    a, b = np.flatnonzero(tri), np.flatnonzero(duo)
    chosen = np.concatenate((a, b, s))
    if not len(chosen):
        raise ValueError("No eligible observations")
    family = f[chosen]
    ids = np.array([rows[i]["child"] for i in chosen])
    m = len(a) + len(b)
    lengths = np.unique(f[s], return_counts=True)[1]
    # Row origins are used solely for mapping connected-component labels.
    h = sparse.block_diag([sparse.eye(m)] + [helmert(k) for k in lengths], format="csr")
    h.eliminate_zeros()
    origins = np.ones(len(chosen), bool)
    origins[m + np.cumsum(lengths) - 1] = False
    d = np.vstack((x[a] - (p1[a]+p2[a])/2, t1[b] - p1[b]/2, x[s]))
    controls = sparse.block_diag([
        sparse.csr_matrix(np.column_stack((np.ones(len(a)), p1[a], p2[a], cov[a]))),
        np.column_stack((np.ones(len(b)), p1[b], cov[b])),
        cov[s],
    ], format="csr")
    nuisance = (h @ controls).toarray()
    # Remove numerical remnants of family-constant covariates after Helmert.
    norms = np.linalg.norm(nuisance, axis=0)
    original = np.sqrt(controls.power(2).sum(axis=0).A1)
    keep = norms > 1e-12 * original
    q, r, _ = qr(nuisance[:, keep] / norms[keep], mode="economic", pivoting=True)
    q = q[:, :int((np.abs(np.diag(r)) > 1e-10).sum())]
    direct = h @ d
    singular = np.linalg.svd(direct - q @ (q.T @ direct), compute_uv=False)
    if len(singular) < x.shape[1] or singular[-1] <= max(1e-12, singular[0] * 1e-10):
        raise ValueError("Rank deficient within-family contrasts after controls")
    z = np.column_stack((direct, q))
    if z.shape[0] <= z.shape[1]:
        raise ValueError("No residual degrees of freedom for GLS")
    groups = family[origins]
    active = np.unique(groups[np.max(np.abs(direct), axis=1) > 1e-12])
    counts = dict(children=len(ids), families=len(np.unique(family)), transformed_rows=h.shape[0],
                  trios=len(a), duos=len(b), sibs_only=len(s), design_rank=z.shape[1],
                  zero_contrast_families=int(len(np.unique(family)) - len(active)),
                  contrast_condition=float(singular[0] / singular[-1]))
    return ids, family, h, origins, h @ y[chosen], z, counts


def _symmetric(entries, n):
    values, i, j = entries
    lower = sparse.csr_matrix((np.asarray(values, float), (i, j)), shape=(n, n))
    if lower.nnz != len(values):
        raise ValueError("Duplicate retained relatedness pair, including a reversed duplicate")
    return lower + sparse.tril(lower, k=-1).T


def _components(ids, family, h, origins, path, threshold):
    from snipar.pgs import make_grms

    if not 0 <= threshold < .8:
        raise ValueError("Require 0 <= sparse threshold < 0.8")
    idx = {i: j for j, i in enumerate(ids)}
    entries = make_grms(family, ibdrel_path=str(path), id_dict=idx, keep=ids, sparse_thresh=threshold)
    k, s = [_symmetric(item, len(ids)) for item in entries]
    pairs = sparse.tril(k, k=-1).tocoo()
    if not pairs.nnz:
        raise ValueError("No retained relatedness pairs among eligible children")
    cross = int(np.count_nonzero(family[pairs.row] != family[pairs.col]))
    # Thresholding can damage PSD. Only the kernel used in the likelihood
    # needs to be PSD. Diagonal dominance is a cheap sufficient check.
    kernels = {}
    for key, matrix in (("grm", k), ("family", s)):
        mat = (h @ matrix @ h.T).tocsc()
        mat = (mat + mat.T) * .5
        mat.data[np.abs(mat.data) < 1e-14] = 0.
        mat.eliminate_zeros()
        kernels[key] = mat
    projected = kernels["grm"]
    if np.any(2*projected.diagonal() < abs(projected).sum(axis=1).A1 - 1e-10):
        low = eigsh(projected, k=1, which="SA", return_eigenvectors=False, tol=1e-8,
                    v0=np.random.default_rng(914).normal(size=projected.shape[0]))[0]
        if low < -1e-9:
            raise ValueError("Projected GRM is indefinite. Check pair values and sparsification.")
    n, components = connected_components(k + s, directed=False)
    return kernels, components[origins], dict(retained_pairs=int(pairs.nnz), between_family_pairs=cross,
                                               connected_components=int(n),
                                               largest_component=int(np.bincount(components).max()))


def _estimable(kernels, q):
    """Identify independent covariance directions after fixed-effect projection.

    For M = I - QQ', compare MA_iM by their Frobenius Gram matrix, avoiding
    materialization of M or any dense matrix of order n.
    """
    mats = [sparse.eye(len(q), format="csc"), *kernels.values()]
    aq = [a @ q for a in mats]
    qaq = [q.T @ v for v in aq]
    gram = np.array([[a.multiply(b).sum() - 2*np.sum(aq[i]*aq[j]) + np.sum(qaq[i]*qaq[j])
                      for j, b in enumerate(mats)] for i, a in enumerate(mats)])
    keep = [0]
    for i in range(1, len(mats)):
        index = keep + [i]
        test = gram[np.ix_(index, index)]
        if np.linalg.eigvalsh(test)[0] > 1e-10 * np.max(np.diag(gram)):
            keep.append(i)
    return [k for i, k in enumerate(kernels, 1) if i in keep]


def _fit_covariance(y, z, kernels, fixed):
    """Profile the residual scale. Use SNIPar's sparse solves for all REML evaluations."""
    from snipar.slmm import LinearMixedModel

    q = np.linalg.qr(z, mode="reduced")[0]
    keys = list(kernels) if fixed is not None else _estimable(kernels, q)
    arrays = []
    for name in keys:
        lower = sparse.tril(kernels[name], format="coo")
        arrays.append((lower.data, lower.row, lower.col))
    if fixed is not None:
        if len(fixed) != 3 or not np.isfinite(fixed).all() or min(fixed) < 0 or fixed[-1] <= 0:
            raise ValueError("Supply finite nonnegative GRM, family and positive residual variances")
        components = np.asarray(fixed, float)
    else:
        # The restricted likelihood is invariant to adding any combination
        # of fitted columns. Strip the mean here for numerical stability.
        r = y - q @ (q.T @ y)
        df = len(y) - z.shape[1]
        if np.linalg.norm(r) < 1e-12 * max(1., np.linalg.norm(y)):
            raise ValueError("REML requires nonzero residual phenotype variation")

        def profile(theta):
            ratios = np.r_[np.expm1(theta), 1.]
            model = LinearMixedModel(r, arrays, varcomps=ratios, covar_X=q)
            info = q.T @ model.Vinv_Z
            coef = np.linalg.solve(info, q.T @ model.Vinv_y)
            residual = r - q @ coef
            scale = residual @ model.V_lu.solve(residual) / df
            sign, logdet = np.linalg.slogdet(info)
            if sign <= 0 or scale <= 0 or not np.isfinite(scale):
                raise ValueError("Unstable GLS information or invalid residual variance")
            nll = (model.V_logdet + logdet + df * np.log(scale)) / 2
            return nll, scale * ratios

        theta = np.zeros(len(keys))
        if keys:
            result = minimize(lambda x: profile(x)[0], np.full(len(keys), .35),
                              method="L-BFGS-B", bounds=[(0., 18.)] * len(keys))
            if not result.success or np.max(result.x) >= 18.:
                raise ValueError(f"REML did not find a finite interior residual variance ({result.message})")
            theta = result.x
        components = profile(theta)[1]
    model = LinearMixedModel(y, arrays, varcomps=components, covar_X=z)
    values = dict(zip(keys + ["residual"], map(float, components)))
    omitted = [name for name in kernels if name not in keys]
    return model, values, omitted


def _sandwich(z, estimate, model, groups, k):
    """Cluster complete covariance blocks, preserving cross-family edges."""
    g = int(groups.max()) + 1
    if g < 2:
        return dict(status="one connected component", groups=g)
    inv = np.linalg.inv(z.T @ model.Vinv_Z)
    contributions = model.Vinv_Z * (model.y - z @ estimate)[:, None]
    influence = np.zeros((g, k))
    np.add.at(influence, groups, contributions @ inv[:, :k])
    cov = influence.T @ influence * (g/(g-1))
    se = np.sqrt(np.diag(cov))
    width = t.ppf(.975, g-1)*se
    return dict(status="ok", groups=g, covariance=cov.tolist(), se=se.tolist(),
                lower=(estimate[:k]-width).tolist(), upper=(estimate[:k]+width).tolist())


def fit_grm(path, axes, baseline=None, covariates=(), grm=None, sparse_thresh=.05,
            variance_components=None):
    """Pooled mixed model with known or REML-estimated covariance components."""
    if grm is None:
        raise ValueError("Supply a sparse SNIPar relatedness file")
    data = load_scores(path, axes, baseline, covariates)
    ids, family, h, origins, y, z, counts = _design(data)
    kernels, groups, graph = _components(ids, family, h, origins, grm, sparse_thresh)
    model, components, omitted = _fit_covariance(y, z, kernels, variance_components)
    info = z.T @ model.Vinv_Z
    estimate = np.linalg.solve(info, z.T @ model.Vinv_y)
    k = len(axes)
    cov = np.linalg.inv(info)[:k, :k]
    se = np.sqrt(np.diag(cov))
    width = norm.ppf(.975)*se
    pooled = dict(counts, status="ok", beta=estimate[:k].tolist(), covariance=cov.tolist(),
                  se=se.tolist(), lower=(estimate[:k]-width).tolist(), upper=(estimate[:k]+width).tolist(),
                  component_sandwich=_sandwich(z, estimate, model, groups, k))
    warnings = []
    if graph["between_family_pairs"] == 0:
        warnings.append("No retained cross-family pairs. Check GRM sample IDs and cutoff.")
    if graph["connected_components"] < 30 or graph["largest_component"] > .1*len(ids):
        warnings.append("Few or uneven independent components can invalidate sandwich intervals.")
    if omitted:
        warnings.append("Some covariance directions are redundant after projection. Variances cannot be separated.")
    if any(value < 1e-8 * components["residual"] for value in components.values()):
        warnings.append("A fitted variance is at or near zero.")
    return dict(axes=list(axes), baseline=baseline, covariates=list(covariates), rows=len(data[0]),
                units=("outcome per full fraction replacing " + baseline if baseline else
                       "outcome per specified diploid score unit"),
                method="joint sparse GLS", variance_method="fixed" if variance_components is not None else "REML",
                variance_components=components, redundant_components=omitted, sparse_threshold=sparse_thresh,
                graph=graph, models={"pooled": pooled}, warnings=warnings)


def main(argv=None, *, require_grm=True):
    command = "grm" if require_grm else "fit"
    parser = argparse.ArgumentParser(
        prog="pgs.py --transmission " + command,
        description="Estimate within-family associations from ancestry or PC scores.")
    from .native import add_outcomes, analysis_inputs, describe_outcome
    add_outcomes(parser)
    parser.add_argument("--scores", required=True, dest="path")
    parser.add_argument("--axes", nargs="+", required=True)
    parser.add_argument("--baseline", help="Omitted source. Omit only for unconstrained scores.")
    parser.add_argument("--covariates", nargs="+", default=[])
    parser.add_argument("--grm", required=require_grm, help="KING ID1 ID2 PropIBD or relatedness table")
    parser.add_argument("--sparse-thresh", "--sparse_thresh", type=float)
    parser.add_argument("--variance-components", nargs=3, type=float,
                        metavar=("GENOMIC", "FAMILY", "RESIDUAL"), help="Fix variances instead of fitting REML")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.grm is None and (args.variance_components is not None or args.sparse_thresh is not None):
        parser.error("--variance-components and --sparse-thresh require --grm")
    target = args.out
    scores, covariates, meta = analysis_inputs(args, args.path)
    if args.grm is None:
        from .estimate import fit_file
        result = fit_file(scores, args.axes, args.baseline, covariates)
    else:
        threshold = .05 if args.sparse_thresh is None else args.sparse_thresh
        result = fit_grm(scores, args.axes, args.baseline, covariates, args.grm,
                         threshold, args.variance_components)
    result = describe_outcome(result, meta)
    target.parent.mkdir(exist_ok=True, parents=True)
    target.write_text(json.dumps(result, allow_nan=False, indent=2)+"\n")
    if args.grm is None and result["models"]["pooled"]["status"] != "ok":
        parser.error(f"Pooled fit unavailable. Inspect {target}")


if __name__ == "__main__":
    main()
