"""Within-family ancestry adjustment of pooled IBD GRDR on its original scale.

The fitted variance kernel is held fixed. No dense matrix indexed by pairs
of participants is needed. See the Supplementary Note, population heritability.
"""
import csv
from pathlib import Path

import numpy as np

from .wfadmix import estimate as wf


def arguments(group):
    inputs = group.add_mutually_exclusive_group()
    inputs.add_argument('--ancestry-proportions', '--ancestry-scores', type=Path,
                        help='IID plus one fraction per source, or WFAdmix scores.tsv[.gz]. '
                             'Estimate the ancestry contribution on the original trait scale.')
    inputs.add_argument('--pc-scores', type=Path, nargs='+', action='extend', metavar='FILE',
                        help='One pgs.py --robust .pgs.txt per axis, or a single IID or WFAdmix table. '
                             'Use PC loadings trained in independent families.')
    group.add_argument('--min-pc-coverage', type=float, metavar='FRACTION',
                       help='Minimum shared marker and weight coverage for every measured child in '
                            'each robust PGS file (default 0.98).')
    group.add_argument('--ancestry-baseline', help='Reference source for proportions (last by default).')
    group.add_argument('--ancestry-groups', type=Path, metavar='FILE',
                       help='Optional id and group table for --pc-scores or --ancestry-proportions. '
                            'Report the variance of predicted group means in .group_means.tsv.')
    group.add_argument('--ancestry-pedigree', type=Path,
                       help='Original pedigree for parent lookup in IID tables or validation of supplied parent IDs.')


def _residual(q, x):
    return x - q @ (q.T @ x)


def _working(home, rho, x):
    sums = np.zeros((home.max() + 1, x.shape[1]))
    np.add.at(sums, home, x)
    return (1-rho)*x + rho*sums[home]


def _regression(scores, y, q, home, block):
    """Solve Z'(y-X delta)=0, accounting for the unobserved side of duos."""
    x = scores['x']
    args = (home, x, scores['p1'], scores['p2'], scores['t1'], q[:, 1:])
    masks = wf.design_masks(y, *args)[:3]
    parts = wf.designs(y, *args)['pooled']
    z = np.zeros_like(x)
    for mask, part in zip(masks, parts):
        if part is not None:
            z[mask] = part[0]
    z = _residual(q, z)
    v = _residual(q, x)
    response = z.T @ v
    k = x.shape[1]
    singular = np.linalg.svd(response, compute_uv=False)
    if (not np.isfinite(singular).all() or singular[-1] <= 1.e-6*singular[0]
            or singular[-1] <= 1.e-14*np.linalg.norm(x)**2):
        raise ValueError("Insufficient independent within-family variation for these contrasts. "
                         "Check ancestry sources, transmissions and duplicate covariates.")
    F = np.linalg.solve(response, z.T).T
    delta = F.T @ y
    residual = np.zeros_like(y)
    for mask, part in zip(masks, wf.designs(y-x@delta, *args)['pooled']):
        if part is not None:
            residual[mask] = part[1]
    active = np.logical_or.reduce(masks)
    names, groups = np.unique(block[active], return_inverse=True)
    g = len(names)
    # A structurally eligible pedigree may have no ancestry segregation.
    # Check how much of any direction one pedigree can determine.
    orthogonal = np.linalg.qr(z[active])[0]
    leverage = np.bincount(groups.ravel(), weights=np.sum(orthogonal**2, axis=1))
    for index in np.flatnonzero(leverage >= 1-1.e-8):
        if np.linalg.norm(orthogonal[groups.ravel()==index], ord=2)**2 >= 1-1.e-8:
            raise ValueError("A single pedigree determines an ancestry contrast. "
                             "More independent transmissions are needed for slope SEs.")
    if g < 2:
        raise ValueError("At least two informative pedigree blocks are needed for slope SEs")
    sums = np.zeros((g, k))
    np.add.at(sums, groups.ravel(), F[active]*residual[active, None])
    covariance = (sums.T @ sums)*g/(g-1)
    sizes = {label: int(mask.sum()) for label, mask in zip(('trio', 'duo', 'siblings'), masks)}
    sizes['unused_for_slope'] = int((~active).sum())
    diagnostics = dict(children=sizes, slope_blocks=g, response_singular_values=singular.tolist(),
                       response_matrix=np.linalg.solve(z.T @ z, response).tolist(),
                       maximum_block_leverage=float(leverage.max()),
                       blocks_with_variation=int(np.sum(leverage > 1.e-12)),
                       transmission_ss=np.sum(z*z, axis=0).tolist())
    if diagnostics['blocks_with_variation'] < 30 or leverage.max() > .25:
        diagnostics['warning'] = 'Limited independent transmission information. Check slope stability.'
    return v, F, covariance, diagnostics


def _group_means(x, codes, delta, covariance):
    """Summarize predicted differences on the residual unit-variance scale.

    All measured participants enter, even those without a transmission
    contrast. Conditional on the scores, labels and phenotype variance,
    slope estimation contributes trace(B Cov(delta)) to the squared signal.
    """
    from scipy.stats import chi2

    counts = np.bincount(codes)
    means = np.zeros((len(counts), x.shape[1]))
    np.add.at(means, codes, x)
    means = means / counts[:, None] - x.mean(axis=0)
    B = means.T @ (counts[:, None] * means) / len(x)
    plugin = float(delta @ B @ delta)
    noise = float(np.trace(B @ covariance))

    # Bound the change in ||sqrt(B) delta|| over the joint 95% slope
    # ellipsoid. This also works at zero, where the linear gradient vanishes.
    eig, vec = np.linalg.eigh((covariance + covariance.T) / 2)
    L = vec * np.sqrt(np.maximum(0., eig))
    top = max(0., np.linalg.eigvalsh(L.T @ B @ L)[-1])
    radius = np.sqrt(chi2.ppf(.95, len(delta)) * top)
    centre = np.sqrt(max(0., plugin))
    return dict(n=len(x), groups=len(counts), plugin_fraction=plugin, noise_fraction=noise,
                predicted_between_fraction=plugin - noise,
                conditional_lower95=float(max(0., centre - radius)**2),
                conditional_upper95=float((centre + radius)**2))


def adjust(scores, y, q, home, block, apply, gram, rho, *, scale=1.):
    """y is the projected, unit-variance trait. q is orthonormal, intercept first.

    apply multiplies a 2D argument by the fitted GRDR kernel K. gram is the
    standardized trace Gram for K and the phenotype variance kernel M_q/n.
    scale converts slopes to the original phenotype units.
    """
    n = len(y)
    home = np.unique(home, return_inverse=True)[1].ravel()
    x, F, sandwich, info = _regression(scores, y, q, home, np.asarray(block))
    if 'pc_coverage' in scores:
        info['pc_coverage'] = scores['pc_coverage']
        if 'warning' in scores:
            info['warning'] = ' '.join(filter(None, (scores['warning'], info.get('warning'))))
    d = x.shape[1]
    actions = apply(np.column_stack((y, x)))
    raw = float(y @ actions[:, 0])
    kx = actions[:, 1:]
    delta = F.T @ y
    if 'group_codes' in scores:
        info['group_means'] = _group_means(x, scores['group_codes'], delta, sandwich)
    B = np.column_stack((F, kx))
    # Two low rank quadratic forms for the restored variance and change
    # in the segregation variance after removing the fitted predictor.
    restore = np.zeros((2*d, 2*d))
    restore[:d, :d] = x.T @ x / n
    G = x.T @ kx
    residual = np.zeros_like(restore)
    residual[:d, :d] = (G + G.T)/2
    residual[d:, :d] = residual[:d, d:] = -np.eye(d)
    terms = (restore, residual)
    s = B.T @ y
    omega_B = _working(home, rho, B)
    inner = B.T @ omega_B
    plugin = np.array([s @ J @ s for J in terms])
    offsets = np.array([np.trace(J @ inner) for J in terms])
    add, change_residual = plugin - offsets
    net = add + change_residual

    # Gaussian working covariance for K, M_q/n, B J_add B' and B J_res B'.
    central = np.zeros((4, 4))
    central[:2, :2] = 2*gram
    for j, action in enumerate((apply(omega_B), _residual(q, omega_B)/n)):
        cross = omega_B.T @ action
        for i, J in enumerate(terms, 2):
            central[i, j] = central[j, i] = 2*np.trace(J @ cross)
    for i, J in enumerate(terms, 2):
        for j, H in enumerate(terms, 2):
            central[i, j] = 2*np.trace(J @ inner @ H @ inner)
    mean = x @ delta
    mu = B.T @ mean
    W = np.column_stack((kx @ delta, mean/n, *[B @ (J @ mu) for J in terms]))
    noncentral = central + 4*W.T @ _working(home, rho, W)
    labels = ['raw', 'adjusted', 'change', 'restored', 'residual_part']
    values = np.array([raw, raw+net, net, add, raw+change_residual])
    gradient = np.array([[1, 0, 0, 0], [1, 0, 1, 1], [0, 0, 1, 1],
                         [0, 0, 1, 0], [1, 0, 0, 1]], dtype=float)
    gradient[:, 1] = -values
    paired = gradient @ noncentral @ gradient.T
    se = np.sqrt(np.maximum(0, paired.diagonal()))
    info.update(method='fixed_joint12', n=n, format=scores['format'],
                axes=scores['axes'], baseline=scores['baseline'],
                slope=(delta*scale).tolist(), slope_se=(np.sqrt(sandwich.diagonal())*scale).tolist(),
                slope_covariance=(sandwich*scale**2).tolist(),
                plugin=float(raw+plugin.sum()), noise=float(offsets.sum()),
                noise_square=float(offsets[0]), paired_labels=labels,
                paired_covariance=paired.tolist(), raw_se_noncentral=float(se[0]))
    # Preserve the primary fit's conventional central SE. For a difference,
    # use the correlated noncentral errors in paired_covariance throughout.
    se[0] = np.sqrt(max(0., gradient[0] @ central @ gradient[0]))
    for key, value, error in zip(labels, values, se):
        info[key] = float(value)
        info[key+'_se'] = float(error)
    return info


def from_fit(scores, y, covariates, home, block, row, qc):
    kernel = qc.pop('fixed_anchor')
    summary = qc['component_summary']
    labels = summary['labels']
    weights = np.zeros((len(labels)+1, 2))
    weights[:-1, 0] = [row['weights'].get(label, 0.) for label in labels]
    weights[-1, 1] = 1.
    gram = weights.T @ np.asarray(summary['standardized_trace_gram']) @ weights
    q = np.linalg.qr(np.column_stack((np.ones(len(y)), covariates)))[0]
    scale = np.sqrt(qc['reference_variance'])
    out = adjust(scores, _residual(q, y)/scale, q, home, block, kernel.matmat,
                 gram, qc['rho'], scale=scale)
    if not np.allclose([out['raw'], out['raw_se']], [row['h2'], row['working_se']],
                       rtol=2.e-6, atol=2.e-8):
        raise ValueError("Ancestry kernel does not reproduce the primary GRDR estimate and SE")
    return out


def write(out, trait, info):
    with Path(str(out)+'.ancestry.tsv').open('w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['trait', 'quantity', 'axis', 'baseline', 'estimate', 'se'])
        for key in info['paired_labels']:
            writer.writerow([trait, key, '', '', info[key], info[key+'_se']])
        for name, value, se in zip(info['axes'], info['slope'], info['slope_se']):
            writer.writerow([trait, 'slope', name, info['baseline'], value, se])
    if 'group_means' in info:
        summary = info['group_means']
        with Path(str(out)+'.group_means.tsv').open('w', newline='') as f:
            writer = csv.DictWriter(f, summary.keys(), delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerow(summary)
