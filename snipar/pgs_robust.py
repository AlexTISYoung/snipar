"""Design-specific GLS and covariance-aware meta-analysis of direct PGS effects."""

import numpy as np
import numpy.ma as ma
import pandas as pd
from scipy.linalg import qr

from snipar import slmm
from snipar.pgs import make_grms, write_pgs_effects
from snipar.utilities import make_id_dict


# The first score in each design identifies the direct effect. In a duo,
# only transmission from the observed parent is randomized conditional on
# that parent's genotype (Guan et al. 2025, doi:10.1038/s41588-025-02118-0).
_PREDICTORS = {
    'siblings': ('proband', 'sibship'),
    'trio': ('proband', 'paternal', 'maternal'),
    'paternal_duo': ('paternal_haplotype', 'paternal'),
    'maternal_duo': ('maternal_haplotype', 'maternal'),
}


def _align_values(source, ids):
    """Align phenotype or covariates without changing the caller's arrays."""
    source_rows = pd.Index(source.ids).get_indexer(ids)
    matched = source_rows >= 0
    values = np.full((len(ids), source.gts.shape[1]), np.nan)
    values[matched] = ma.asarray(source.gts[source_rows[matched]], dtype=float).filled(np.nan)
    return values


def _independent_covariates(covariates):
    """Select independent nuisance covariates within one design, retaining its intercept."""
    centered = covariates - covariates.mean(axis=0)
    norms = np.linalg.norm(centered, axis=0)
    varying = np.flatnonzero(np.ptp(covariates, axis=0) > 0)
    if not varying.size:
        return varying
    _, triangular, pivot = qr(centered[:, varying] / norms[varying], mode='economic', pivoting=True)
    diagonal = np.abs(np.diag(triangular))
    tolerance = diagonal.max() * max(centered.shape) * np.finfo(float).eps
    return np.sort(varying[pivot[:np.count_nonzero(diagonal > tolerance)]])


def _group_inputs(pg, response, covariates, covariate_names, phased):
    observed_father, observed_mother = (pg.par_status == 0).T
    both_observed = observed_father & observed_mother
    eligible = dict(siblings=~(observed_father | observed_mother) if phased else ~both_observed,
                    trio=both_observed)
    if phased:
        eligible.update(paternal_duo=observed_father & ~observed_mother,
                        maternal_duo=~observed_father & observed_mother)
    complete = np.isfinite(response) & np.isfinite(covariates).all(axis=1)
    groups = {}
    matrices = {}
    for name, use in eligible.items():
        predictors = _PREDICTORS[name]
        rows = np.flatnonzero(use & complete)
        if not len(rows):
            groups[name] = dict(n=0, status='no_complete_observations')
            continue
        if any(term not in pg.sid_dict for term in predictors):
            groups[name] = dict(n=0, status='missing_score_columns')
            continue
        columns = [pg.sid_dict[term] for term in predictors]
        scores = ma.asarray(pg.gts[np.ix_(rows, columns)], dtype=float).filled(np.nan)
        usable_scores = np.isfinite(scores).all(axis=1)
        rows = rows[usable_scores]
        if not len(rows):
            groups[name] = dict(n=0, status='no_complete_observations')
            continue
        covar = covariates[rows]
        keep_covar = _independent_covariates(covar)
        design = np.column_stack((scores[usable_scores], np.ones(len(rows)), covar[:, keep_covar]))
        names = np.asarray((*predictors, 'intercept', *covariate_names[keep_covar]))
        group = groups[name] = dict(n=len(rows), ids=pg.ids[rows], columns=names)
        if len(rows) <= design.shape[1]:
            group['status'] = 'insufficient_observations'
            continue
        norms = np.linalg.norm(design, axis=0)
        if (norms == 0).any() or np.linalg.matrix_rank(design / norms) < design.shape[1]:
            group['status'] = 'collinear_design'
            continue
        group['status'] = 'ok'
        matrices[name] = (rows, design)
    return groups, matrices


def _joint_design(matrices):
    """Build pooled REML fixed effects with one coefficient per term and design."""
    n_rows = sum(len(x) for x in matrices)
    n_terms = sum(x.shape[1] for x in matrices)
    joint = np.zeros((n_rows, n_terms))
    first_row = first_term = 0
    for x in matrices:
        stop_row, stop_term = first_row + len(x), first_term + x.shape[1]
        joint[first_row:stop_row, first_term:stop_term] = x
        first_row, first_term = stop_row, stop_term
    return joint


def _direct_covariance(model, score_weights):
    """Apply the pooled phenotype covariance to the group GLS weights."""
    if model._family is None:
        return score_weights.T @ (model.V @ score_weights)
    partition = model._family
    totals = slmm._group_columns(score_weights, partition.codes, len(partition.sizes))
    sibling, residual = model.varcomps
    return (residual + model.jitter) * (score_weights.T @ score_weights) + sibling * (totals.T @ totals)


def fit_robust_pgs(y, pg, *, covariates=None, ibdrel_path=None, sparse_thresh=.05,
                   outprefix=None, variance_components=None, phased=True):
    """Estimate and combine direct PGS effects from disjoint family designs.

    ``pg.par_status`` records which parents are observed, and ``pg`` contains
    scores named in ``_PREDICTORS``. The sibship score includes the proband.
    With ``phased=False``, the sibling design also uses sibships with one
    observed parent and the two transmission designs are skipped. Both modes
    estimate the paternal and maternal non-transmitted coefficients in trios.
    Fit GRM (when provided), sibling, and residual variance components once
    by REML with design-specific fixed effects. Each design uses the marginal
    covariance of its own cohort. Cross-design covariance comes from the full
    phenotype covariance, including related participants in different designs.
    Given ``variance_components``, use them in GRM, sibling, residual order
    (omit GRM with no GRM file). Groups without identifiable designs are kept
    in the status table and omitted from meta-analysis.
    """
    if pg.fams is None or pg.par_status is None or pg.sid_dict is None:
        raise ValueError('Robust PGS requires family IDs, observed parental status and named scores')
    if 'proband' not in pg.sid_dict:
        raise ValueError('Robust PGS requires a proband score')
    response = _align_values(y, pg.ids)[:, 0]
    covar = np.empty((len(pg.ids), 0)) if covariates is None else _align_values(covariates, pg.ids)
    covar_names = np.empty(0, dtype=str) if covariates is None else covariates.sid
    groups, available = _group_inputs(pg, response, covar, covar_names, phased)
    if not available:
        raise ValueError('No robust PGS design has enough complete, linearly independent observations')

    selected = np.concatenate([rows for rows, _ in available.values()])
    designs = [x for _, x in available.values()]
    ids, families = pg.ids[selected], pg.fams[selected]
    components = () if ibdrel_path is None else make_grms(
        families, ibdrel_path=ibdrel_path, id_dict=make_id_dict(ids), keep=ids,
        sparse_thresh=sparse_thresh,
    )
    fixed = _joint_design(designs) if variance_components is None else None
    model = slmm.LinearMixedModel(response[selected], components, varcomps=variance_components,
                                  covar_X=fixed, family_labels=families if not components else None)
    if variance_components is None:
        model.scipy_optimize()

    score_weights = np.zeros((len(selected), len(available)))
    estimated = []
    start = 0
    for index, (name, (_, design)) in enumerate(available.items()):
        rows = np.arange(start, start + len(design))
        factor = model._factor_for_rows(rows)
        alpha, covariance, weights = slmm._fit_gls_batch(
            design[..., None], factor, factor.solve(model.y[rows]), None, return_weights=True,
        )
        if np.isfinite(alpha).all():
            groups[name].update(estimates=alpha[0], covariance=covariance[0])
            score_weights[rows, index] = weights[:, 0]
            estimated.append(index)
        else:
            groups[name]['status'] = 'collinear_design'
        start += len(design)
    if not estimated:
        raise ValueError('No robust PGS design is identifiable under the fitted covariance')

    names = tuple(name for index, name in enumerate(available) if index in estimated)
    covariance = _direct_covariance(model, score_weights[:, estimated])
    covariance = (covariance + covariance.T) * .5
    effects = np.array([groups[name]['estimates'][0] for name in names])
    try:
        np.linalg.cholesky(covariance)
        precision = np.linalg.solve(covariance, np.ones(len(names)))
    except np.linalg.LinAlgError as error:
        raise ValueError('Robust PGS cross-design covariance is not positive definite') from error
    variance = 1 / precision.sum()
    weights = precision * variance
    trio = groups['trio']
    ntc = dict(paternal=(np.nan, np.nan), maternal=(np.nan, np.nan))
    if trio['status'] == 'ok':
        for parent in ntc:
            index = np.flatnonzero(trio['columns'] == parent)[0]
            ntc[parent] = (float(trio['estimates'][index]), float(np.sqrt(trio['covariance'][index, index])))
    result = dict(estimate=float(weights @ effects), se=float(np.sqrt(variance)), variance=float(variance),
                  designs=names, groups=groups, covariance=covariance, weights=weights,
                  variance_components=model.varcomps, ntc=ntc)
    if outprefix is not None:
        _write_results(outprefix, result)
    return result


def _write_results(outprefix, result):
    paternal, maternal = (result['ntc'][parent] for parent in ('paternal', 'maternal'))
    # This table uses marginal standard errors. The direct-design sampling
    # covariances are written separately below.
    estimates = [result['estimate'], paternal[0], maternal[0]]
    marginal_variances = np.diag([result['variance'], paternal[1] ** 2, maternal[1] ** 2])
    effects = {'robust': ((estimates, marginal_variances), ['direct', 'paternal_ntc', 'maternal_ntc'])}
    for name in result['designs']:
        group = result['groups'][name]
        effects['robust.' + name] = ((group['estimates'], group['covariance']), group['columns'])
    write_pgs_effects(outprefix, effects)
    designs = result['designs']
    weights = dict(zip(designs, result['weights']))
    summary = [(name, group['n'], group['status'], weights.get(name, np.nan))
               for name, group in result['groups'].items()]
    pd.DataFrame(summary, columns=['design', 'n', 'status', 'meta_weight']).to_csv(
        f'{outprefix}.robust.designs.txt', sep='\t', na_rep='NA', index=False,
    )
    pd.DataFrame(result['covariance'], index=designs, columns=designs).to_csv(
        f'{outprefix}.robust.vcov.txt', sep='\t', index_label='design',
    )
