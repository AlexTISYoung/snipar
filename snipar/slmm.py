from operator import attrgetter
from typing import Tuple, NamedTuple, Sequence
from typing import Literal
from itertools import product

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from numpy.linalg import slogdet, solve
from scipy.linalg import cho_factor, cho_solve, qr
from scipy.sparse import csc_matrix, tril
from scipy.sparse.linalg import splu, SuperLU, cg
from numba import njit
from snipar.types import FamLabels, SparseGRMRepr, Ids, IdDict
from snipar.gtarray import gtarray




def _solve_snp_effects(information, scores):
    """Solve for one coefficient vector per SNP using an explicit RHS column."""
    return solve(information, scores[..., None])[..., 0]


def build_sib_arr(fam_labels: FamLabels) -> SparseGRMRepr:    
    """Build lower-triangular nonzero entries of sibship matrix.

    Args:
        fam_labels (FamLabels): ndarray of family id strings corresponding to each individual.

    Returns:
        SparseGRMRepr: sparse GRM representation.
    """
    partition = _FamilyPartition(fam_labels)
    entries = (partition.sizes * (partition.sizes + 1) // 2).sum()
    rows, columns = _family_coordinates(partition.rows, partition.offsets, entries)
    return np.ones(entries, dtype=np.uint8), rows, columns


def build_ibdrel_arr(ibdrel_path: str, id_dict: IdDict,
                     keep: Ids,
                     thres: float = 0.05) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build ibd relatedness array (lower triangular entries) and corresponding indices from KING ibdseg output.

    Args:
        ibdrel_path (str): Path to ibdseg output.
        id_dict (IdDict): dictionary of id-index pairs.
        keep (Ids): list of ids to keep.
        ignore_sib (bool): whether to set sibling entries to 0.
        thres (float, optional): sparsity threshold. Defaults to 0.0205.

    Returns:
        SparseGRMRepr: sparse GRM representation.
    """
    with open(ibdrel_path) as grm:
        header = grm.readline().split()
    if not {'ID1', 'ID2'}.issubset(header):
        raise ValueError('GRM should have ID1 and ID2 columns.')
    if 'PropIBD' in header:
        relcol = 'PropIBD'
    elif 'relatedness' in header:
        relcol = 'relatedness'
    else:
        raise ValueError('GRM should have PropIBD or relatedness column.')
    cohort = pd.Index(keep)
    row_for_sample = np.fromiter((id_dict[iid] for iid in keep), dtype=np.uint32, count=len(keep))
    values, rows, cols = [], [], []
    with pd.read_csv(ibdrel_path, sep=r'\s+', usecols=['ID1', 'ID2', relcol],
                     dtype={'ID1': str, 'ID2': str, relcol: float},
                     keep_default_na=False, chunksize=250_000) as chunks:
        for table in chunks:
            r = table[relcol].to_numpy()
            relevant = r > thres
            r = r[relevant]
            left = cohort.get_indexer(table.loc[relevant, 'ID1'])
            right = cohort.get_indexer(table.loc[relevant, 'ID2'])
            include = (left >= 0) & (right >= 0)
            invalid = np.flatnonzero(include & (r > 0.8))
            if invalid.size:
                result = table.loc[relevant].iloc[invalid[0]]
                raise ValueError(f"Impossible ibd relatedness {result[relcol]} for pair "
                                 f"({result['ID1']}, {result['ID2']}). MZ pairs should be removed.")
            left, right = row_for_sample[left[include]], row_for_sample[right[include]]
            if np.any(left == right):
                raise ValueError('GRM contains a self-pair; diagonal entries are added automatically.')
            values.append(r[include])
            rows.append(np.maximum(left, right))
            cols.append(np.minimum(left, right))
    return (np.concatenate((*values, np.ones(len(keep)))),
            np.concatenate((*rows, row_for_sample)), np.concatenate((*cols, row_for_sample)))


def build_grm_arr(grm_path: str, id_dict: IdDict,
                  thres: float) -> SparseGRMRepr:
    """Build GRM data array and corresponding indices.
    """
    grm_ids = np.loadtxt(f'{grm_path}.grm.id', dtype=str, usecols=1, ndmin=1)
    # GRM indices are one-based. Preserve -1 as the marker for off-cohort IDs.
    index = np.full(grm_ids.size + 1, -1, dtype=np.int64)
    index[1:] = [id_dict.get(iid, -1) for iid in grm_ids]
    arrays = ([], [], [])
    with pd.read_csv(f'{grm_path}.grm.gz', sep=r'\s+', header=None, usecols=[0, 1, 3],
                     dtype={0: np.int64, 1: np.int64, 3: np.float64}, chunksize=250_000) as chunks:
        for chunk in chunks:
            relevant = chunk[3].to_numpy() >= thres
            ids = chunk.loc[relevant, [0, 1]].to_numpy()
            if np.any(ids < 1) or np.any(ids >= len(index)):
                raise ValueError('GCTA GRM index lies outside the .grm.id file')
            row, col = index[ids].T
            valid = (row >= 0) & (col >= 0)
            arrays[0].append(chunk[3].to_numpy()[relevant][valid])
            arrays[1].append(np.maximum(row[valid], col[valid]).astype('uint32'))
            arrays[2].append(np.minimum(row[valid], col[valid]).astype('uint32'))
    return tuple(np.concatenate(chunks) if chunks else np.empty(0, dtype)
                 for chunks, dtype in zip(arrays, ('float64', 'uint32', 'uint32')))


def match_grm_ids(ids: Ids,
                  fam_labels: FamLabels,
                  grm_path: str,
                  grm_source: Literal['gcta', 'ibdrel'],
                  ) -> Tuple[np.ndarray, np.ndarray]:
    """Match ids with GRM individual ids.
    """
    if grm_source == 'gcta':
        grm_ids = np.loadtxt(f'{grm_path}.grm.id', dtype=str, usecols=1, ndmin=1)
    elif grm_source == 'ibdrel':
        pairs = pd.read_csv(grm_path, sep=r'\s+', usecols=['ID1', 'ID2'],
                            dtype=str, keep_default_na=False)
        grm_ids = np.unique(pairs.to_numpy().ravel())
    else:
        raise ValueError('Incorrect source.')
    common = np.isin(ids, grm_ids)
    if not np.any(common):
        raise ValueError('No analysis individuals are present in the GRM.')
    return ids[common], fam_labels[common]


class GradHessComponents(NamedTuple):
    P_y: np.ndarray
    P_varcomp_mats: Tuple[np.ndarray, ...]


def cached_property_depends_on(*args):
    attrs = attrgetter(*args)

    def decorator(func):
        name = f'_cached_{func.__name__}'

        def get(self):
            key = attrs(self)
            cached = self.__dict__.get(name)
            if cached is None or cached[0] != key:
                cached = self.__dict__[name] = (key, func(self))
            return cached[1]

        return property(get, doc=func.__doc__)

    return decorator


def _precision_terms(lu, y, covariates):
    """Precompute the covariate projection in inverse covariance geometry."""
    precision_y = lu.solve(np.asarray(y, dtype=float))
    if covariates is None or not covariates.shape[1]:
        return precision_y, None
    covariates = np.asarray(covariates, dtype=float)
    precision_z = lu.solve(covariates)
    # A covariate may be constant or absent within a particular sample group.
    projected_z = precision_z @ np.linalg.pinv(covariates.T @ precision_z, hermitian=True)
    return precision_y - projected_z @ (covariates.T @ precision_y), (covariates, projected_z)


class _FamilyPartition:
    def __init__(self, labels):
        labels = np.asarray(labels)
        if labels.ndim != 1:
            raise ValueError('Family labels must be one-dimensional')
        self.codes, families = pd.factorize(labels, sort=False)
        if np.any(self.codes < 0):
            raise ValueError('Family labels must be nonmissing')
        self.sizes = np.bincount(self.codes, minlength=len(families))
        self.rows = np.argsort(self.codes, kind='stable')
        self.offsets = np.concatenate(([0], np.cumsum(self.sizes)))


@njit(cache=True, nogil=True)
def _family_coordinates(rows, offsets, entries):
    row_ind, col_ind = np.empty(entries, np.uint32), np.empty(entries, np.uint32)
    entry = 0
    for family in range(len(offsets) - 1):
        start, end = offsets[family], offsets[family + 1]
        for i in range(start, end):
            for j in range(i, end):
                row_ind[entry], col_ind[entry] = rows[j], rows[i]
                entry += 1
    return row_ind, col_ind


@njit(cache=True, nogil=True)
def _group_columns(values, codes, groups):
    sums = np.zeros((groups, values.shape[1]))
    for row in range(len(codes)):
        code = codes[row]
        if code >= 0:
            for j in range(values.shape[1]):
                sums[code, j] += values[row, j]
    return sums


@njit(cache=True, nogil=True)
def _solve_family_covariance(rhs, rows, offsets, within_precision, mean_precision):
    result = np.empty(rhs.shape)
    for f in range(len(mean_precision)):
        start, end = offsets[f], offsets[f + 1]
        if end - start == 1:
            row = rows[start]
            for column in range(rhs.shape[1]):
                result[row, column] = rhs[row, column] * mean_precision[f]
            continue
        for column in range(rhs.shape[1]):
            total = 0.
            for j in range(start, end):
                total += rhs[rows[j], column]
            mean = total / (end - start)
            for j in range(start, end):
                row = rows[j]
                result[row, column] = (rhs[row, column] - mean) * within_precision + mean * mean_precision[f]
    return result


class _FamilyFactor:
    """Exact inverse for a covariance with one shared effect per family."""

    def __init__(self, partition, sibling, residual):
        self.partition = partition
        self.mean_variance = residual + sibling * partition.sizes
        self.within_count = len(partition.rows) - len(partition.sizes)
        self.residual = residual
        if (self.within_count and residual <= 0) or np.any(self.mean_variance <= 0):
            raise RuntimeError('Family covariance is singular')
        self.within_precision = 1 / residual if self.within_count else 0.
        self.mean_precision = 1 / self.mean_variance

    def solve(self, rhs):
        rhs = np.asarray(rhs, dtype=float)
        if rhs.ndim == 1:
            return self.solve(rhs[:, None])[:, 0]
        return _solve_family_covariance(rhs, self.partition.rows, self.partition.offsets,
                                        self.within_precision, self.mean_precision)

    @property
    def logdet(self):
        within = self.within_count * np.log(self.residual) if self.within_count else 0.
        return np.log(self.mean_variance).sum() + within


@njit(cache=True, nogil=True)
def _family_information_slab(gts, rows, offsets, within_precision, mean_precision,
                             precision_y, precision_z, information, scores, cross):
    _, p, n_loci = gts.shape
    n_covariates = precision_z.shape[1]
    family_sum = np.empty((p, n_loci))
    for family in range(len(mean_precision)):
        start, end = offsets[family], offsets[family + 1]
        size = end - start
        family_sum[:] = 0.
        for j in range(start, end):
            row = rows[j]
            for a in range(p):
                for locus in range(n_loci):
                    value = np.float64(gts[row, a, locus])
                    family_sum[a, locus] += value
                    scores[locus, a] += value * precision_y[row]
                    for c in range(n_covariates):
                        cross[locus, a, c] += value * precision_z[row, c]
        if size > 1:
            family_sum /= size
        for a in range(p):
            for b in range(a + 1):
                for locus in range(n_loci):
                    mean_a, mean_b = family_sum[a, locus], family_sum[b, locus]
                    value = size * mean_precision[family] * mean_a * mean_b
                    if size > 1:
                        within = 0.
                        for j in range(start, end):
                            row = rows[j]
                            within += ((gts[row, a, locus] - mean_a)
                                       * (gts[row, b, locus] - mean_b))
                        value += within_precision * within
                    information[locus, a, b] += value
    for a in range(p):
        for b in range(a):
            information[:, b, a] = information[:, a, b]


@njit(cache=True, nogil=True)
def _family_information(gts, rows, offsets, within_precision, mean_precision,
                        precision_y, precision_z):
    """Accumulate small SNP information matrices without solving for every genotype."""
    _, p, n_loci = gts.shape
    information = np.zeros((n_loci, p, p))
    scores = np.zeros((n_loci, p))
    cross = np.zeros((n_loci, p, precision_z.shape[1]))
    # Filtering can store complete SNP columns together. Visit a small slab
    # before revisiting families so these reads fit in cache. SNPs are
    # independent, so every sum still follows the original family and row order.
    if n_loci >= 512 and abs(gts.strides[2]) > abs(gts.strides[0]):
        for first in range(0, n_loci, 32):
            markers = slice(first, first + 32)
            _family_information_slab(gts[..., markers], rows, offsets, within_precision, mean_precision,
                                     precision_y, precision_z, information[markers], scores[markers], cross[markers])
    else:
        _family_information_slab(gts, rows, offsets, within_precision, mean_precision,
                                 precision_y, precision_z, information, scores, cross)
    return information, scores, cross


def _identified_information(information, unadjusted_variance, n):
    # Rank in correlation units, independent of predictor scale.
    k = information.shape[1]
    diagonal = np.diagonal(information, axis1=1, axis2=2)
    projection_tolerance = max(n, k, 16) * np.finfo(float).eps
    valid = np.flatnonzero(np.all(np.isfinite(information), axis=(1, 2)) &
                           np.all(diagonal > projection_tolerance * unadjusted_variance, axis=1))
    scales = np.sqrt(diagonal[valid])
    normalized = information[valid] / scales[:, :, None] / scales[:, None, :]
    # Use one symmetric decomposition to assess rank and invert. A nearly
    # singular projected matrix can pass a separate eigenvalue test and then
    # fail a general inverse because the two routines round differently.
    normalized = (normalized + normalized.transpose(0, 2, 1)) * .5
    spectrum, basis = np.linalg.eigh(normalized)
    identified = spectrum[:, 0] > projection_tolerance * np.maximum(1., spectrum[:, -1])
    basis = basis[identified]
    scales = scales[identified]
    inverse = (basis / spectrum[identified, None, :]) @ basis.transpose(0, 2, 1)
    covariance = inverse / scales[:, :, None] / scales[:, None, :]
    return valid[identified], covariance


def _direct_contrast(information, raw_variances, n):
    """Residualize the direct predictor against the identifiable nuisance span."""
    # Scale before rank determination. An invariant parent dosage, for example,
    # contributes nothing after the intercept but need not invalidate the DGE.
    scale = np.sqrt(np.maximum(0., raw_variances))
    scale[scale == 0] = 1.
    standardized = information / scale[:, :, None] / scale[:, None, :]
    spectrum, basis = np.linalg.eigh(standardized[:, 1:, 1:])
    tolerance = max(n, 16) * np.finfo(float).eps
    inverse = np.divide(1., spectrum, out=np.zeros_like(spectrum), where=spectrum > tolerance)
    nuisance = (basis * inverse[:, None, :]) @ basis.transpose(0, 2, 1)
    contrast = np.ones_like(scale)
    contrast[:, 1:] = -np.einsum('lij,lj->li', nuisance, standardized[:, 1:, 0])
    information_direct = np.einsum('li,li->l', standardized[:, 0, :], contrast)
    valid = np.flatnonzero(information_direct > tolerance)
    variance = 1. / (information_direct[valid] * scale[valid, 0] ** 2)
    contrast = contrast[valid] * (scale[valid, :1] / scale[valid]) * variance[:, None]
    return valid, variance, contrast


def _fit_gls_batch(gts, lu, precision_y, projection, return_weights=False, direct_only=False):
    """Fit individual SNPs using shared covariance and isolate unidentifiable loci."""
    n, k, loci = gts.shape
    columns = 1 if direct_only else k
    alpha = np.full((loci, columns), np.nan)
    covariance = np.full((loci, columns, columns), np.nan)
    weights = np.full((n, loci), np.nan) if return_weights else None
    if (n < k and not direct_only) or not loci:
        return alpha, covariance, weights
    # Limit the work arrays for the multi-right-hand-side SuperLU solve.
    block_size = max(1, min(256, (32 * 1024 ** 2) // (8 * n * k)))
    for start in range(0, loci, block_size):
        block = gts[..., start:start + block_size]
        # Fill the solver's column-major RHS directly, including strided SNP slices.
        x = np.empty((n, k * block.shape[2]), dtype=float, order='F')
        np.copyto(x.reshape(block.shape), block)
        precision_x = lu.solve(x)
        unadjusted_variance = np.einsum('ij,ij->j', x, precision_x).reshape(k, -1).T
        if projection is not None:
            z, projected_z = projection
            precision_x -= projected_z @ (z.T @ precision_x)
        x = x.reshape(n, k, -1).transpose(2, 1, 0)
        precision_x = precision_x.reshape(n, k, -1).transpose(2, 0, 1)
        information = x @ precision_x
        information = (information + information.transpose(0, 2, 1)) * 0.5
        scores = x @ precision_y
        if direct_only:
            valid, variance, contrast = _direct_contrast(information, unadjusted_variance, n)
            covariance[start + valid, 0, 0] = variance
            alpha[start + valid, 0] = np.einsum('lk,lk->l', contrast, scores[valid])
            if return_weights:
                weights[:, start + valid] = np.einsum('lnk,lk->nl', precision_x[valid], contrast)
            continue
        valid, vc = _identified_information(information, unadjusted_variance, n)
        covariance[start + valid] = vc
        alpha[start + valid] = (vc @ scores[valid, :, None])[..., 0]
        if return_weights:
            weights[:, start + valid] = np.einsum('lnk,lk->nl', precision_x[valid], vc[:, :, 0])
    return alpha, covariance, weights


def _fit_family_gls(gts, factor, precision_y, precision_z, covariate_inverse):
    n, p, loci = gts.shape
    alpha = np.full((loci, p), np.nan)
    covariance = np.full((loci, p, p), np.nan)
    if n < p or not loci:
        return alpha, covariance
    partition = factor.partition
    information, scores, cross = _family_information(
        gts, partition.rows, partition.offsets, factor.within_precision,
        factor.mean_precision, precision_y, precision_z,
    )
    unadjusted = np.diagonal(information, axis1=1, axis2=2).copy()
    if precision_z.shape[1]:
        information -= cross @ covariate_inverse @ cross.transpose(0, 2, 1)
    valid, fitted = _identified_information(information, unadjusted, n)
    covariance[valid] = fitted
    alpha[valid] = (fitted @ scores[valid, :, None])[:, :, 0]
    return alpha, covariance


def _combine_direct_effects(effects, covariance):
    """Minimum-variance combination of direct-effect estimates with a common target."""
    try:
        weights = solve(covariance, np.ones(len(effects)))
    except np.linalg.LinAlgError:
        return np.nan, np.nan
    total = weights.sum()
    if total <= 0 or not np.isfinite(total):
        return np.nan, np.nan
    return weights @ effects / total, 1 / total


def _combine_overlapping_effects(effects, covariance):
    """Minimum-variance common DGE among numerically independent influence vectors."""
    # Inverse covariance weighting can subtract nearly parallel estimates with
    # huge coefficients or cancel opposite ones to give artificial precision.
    # Test rank in correlation units, so poorly measured strata are not dropped
    # simply because their marginal variances use a different scale.
    scale = np.sqrt(np.diag(covariance))
    if np.any(~np.isfinite(scale)) or np.any(scale <= 0) or not np.isfinite(covariance).all():
        return np.nan, np.nan
    correlation = covariance / scale[:, None] / scale[None, :]
    correlation = (correlation + correlation.T) * .5
    tolerance = np.sqrt(np.finfo(float).eps)
    spectrum = np.linalg.eigvalsh(correlation)
    if spectrum[0] <= tolerance * spectrum[-1]:
        # Keep established designs first. Adding an exactly duplicated contrast
        # must preserve their estimate and sampling variance. Prune near-null
        # directions, including negative correlations, before forming weights.
        keep = []
        for index in range(len(effects)):
            trial = keep + [index]
            spectrum = np.linalg.eigvalsh(correlation[np.ix_(trial, trial)])
            if spectrum[0] > tolerance * spectrum[-1]:
                keep = trial
        effects, scale = effects[keep], scale[keep]
        correlation = correlation[np.ix_(keep, keep)]
    inverse_scale = 1. / scale
    weights = solve(correlation, inverse_scale) * inverse_scale
    precision = weights.sum()
    if not np.isfinite(precision) or precision <= 0:
        return np.nan, np.nan
    return weights @ effects / precision, 1. / precision


def center_scale_robust_covariates(covariates):
    """Preserve the nuisance span with an intercept, independent of covariate units."""
    # Subtract a measured value before taking the mean, so a large unit
    # offset cannot swallow the small variation around it.
    centered = np.asarray(covariates, dtype=float) - covariates[:1]
    centered -= centered.mean(axis=0)
    scale = np.max(np.abs(centered), axis=0)
    np.divide(centered, scale, out=centered, where=scale > 0)
    return centered


def _robust_nuisance_basis(z, n):
    """Return an intercept and independent covariate directions on the called rows."""
    intercept = np.ones((n, 1))
    if z is None:
        return intercept
    centered = center_scale_robust_covariates(z)
    # Constant covariates, including an existing intercept, vanish on
    # centering. Drop these before allocating a full QR workspace.
    active = np.any(centered != 0., axis=0)
    if not active.any():
        return intercept
    q, r, _ = qr(centered[:, active], mode='economic', pivoting=True)
    diagonal = np.abs(np.diag(r))
    rank = np.count_nonzero(diagonal > diagonal[0] * max(centered.shape) * np.finfo(float).eps)
    return np.column_stack((intercept, q[:, :rank] * np.sqrt(n)))


class _DiagonalFactor:
    def __init__(self, precision):
        self.precision = precision

    def solve(self, rhs):
        return (self.precision if rhs.ndim == 1 else self.precision[:, None]) * rhs


class _RobustGroup(NamedTuple):
    rows: np.ndarray
    columns: int
    transmission_rows: np.ndarray | None = None
    imputed_group: int | None = None


class _FamilyCrossCovariance(NamedTuple):
    left_codes: np.ndarray
    right_codes: np.ndarray
    n_families: int
    left_overlap: np.ndarray
    right_overlap: np.ndarray


def certified_duo_predictors(child, typed_parent, transmitted, counts):
    """Apply the hard-call and origin rules of the three-allele robust design."""
    g, parent = np.rint(child), np.rint(typed_parent)
    t = transmitted
    u = g - t
    # Given typed-parent dosage and the OTHER parent's transmitted allele U,
    # variation in G = T + U comes from the typed parent.
    hard = (np.abs(child - g) <= .02) & (np.abs(typed_parent - parent) <= .02)
    valid = (hard & (counts == 3) & ((t == 0) | (t == 1)) & ((u == 0) | (u == 1)) &
             ((parent - t == 0) | (parent - t == 1)))
    return g, parent, u, valid


class ObservedRobustGLS:
    """Fit family-specific GLS regressions and combine DGE estimates on shared phenotypes.

    The base design identifies trios, sibships, and isolated father or mother
    duos. Optional sibling_parent_roles identifies the typed parent of each
    one-parent sibship proband. Parent-specific regressions estimate a common
    direct effect using the null model's phenotype covariance.

    At a marker with usable parent-of-origin calls, the joint design regresses
    phenotype on offspring dosage, typed-parent dosage and the sibship mean
    allele inherited from the other parent. Its offspring coefficient is the
    common slope on the typed parent's Mendelian transmission deviation plus
    the within-sibship deviation of the other parent's transmitted allele.

    Where the joint design is unavailable, each proband contributes the
    available sibling and/or marginal typed-parent transmission contrast.
    Supplying only marginal transmissions enables these overlapping contrasts
    at all markers. Their covariance includes the residual variance of each
    shared phenotype and the family or GRM covariance between phenotypes.
    """

    def __init__(self, model, design, sibling_parent_roles=None, imputed_groups=()):
        from snipar.read.family import TRIO, SIBSHIP, PATERNAL_DUO, MATERNAL_DUO, ROBUST_DESIGNS

        self.model = model
        design = np.asarray(design)
        if design.shape != (model.n,):
            raise ValueError('Family design must have one entry per phenotype')
        self.groups = []
        self.sibling_group = None
        self.supplemental_in_sibship = np.empty(0, dtype=np.intp)
        for group in range(len(ROBUST_DESIGNS)):
            rows = np.flatnonzero(design == group)
            if rows.size:
                if group == SIBSHIP:
                    self.sibling_group = len(self.groups)
                self.groups.append(_RobustGroup(rows, 3 if group == TRIO else 2))
        for index, (rows, columns) in enumerate(imputed_groups):
            if len(rows):
                self.groups.append(_RobustGroup(rows, columns, imputed_group=index))
        self.n_baseline = len(self.groups)
        self.n_transmission_rows = 0
        if sibling_parent_roles is not None:
            roles = np.asarray(sibling_parent_roles)
            if roles.shape != design.shape or not np.isin(roles, [-1, PATERNAL_DUO, MATERNAL_DUO]).all():
                raise ValueError('Expected one paternal, maternal or absent transmission role per phenotype')
            eligible = np.flatnonzero(roles >= 0)
            if np.any(design[eligible] != SIBSHIP):
                raise ValueError('Additional transmission contrasts require sibling-design probands')
            self.n_transmission_rows = len(eligible)
            if eligible.size:
                self.supplemental_in_sibship = np.searchsorted(self.groups[self.sibling_group].rows, eligible)
            for role in (PATERNAL_DUO, MATERNAL_DUO):
                local = np.flatnonzero(roles[eligible] == role)
                if local.size:
                    self.groups.append(_RobustGroup(eligible[local], 2, local))
        self.original_groups = self.groups
        self.joint = None

    def _prepare(self, joint):
        # Group row sets are constant over a chromosome; all sparse cross
        # blocks and family-code intersections can be reused between batches.
        model = self.model
        self.groups = self.original_groups.copy()
        if joint:
            self.groups.extend(_RobustGroup(group.rows, 3, group.transmission_rows)
                               for group in self.original_groups[self.n_baseline:])
        self.joint = joint
        self.factors = [None] * len(self.groups)
        self.last_subset = [None] * len(self.groups)
        self.diagonal = []
        diagonal_for_rows = {}
        for group in self.groups:
            rows = group.rows
            if id(rows) in diagonal_for_rows:
                self.diagonal.append(diagonal_for_rows[id(rows)])
                continue
            diagonal = None
            if model._family is None:
                within = model.V[rows, :][:, rows]
                within.eliminate_zeros()
                if within.nnz == len(rows):
                    diagonal = within.diagonal()
            elif model._varcomps[0] == 0 or np.unique(model._family.codes[rows]).size == rows.size:
                diagonal = np.full(len(rows), sum(model._varcomps) + model.jitter)
            inverse = 1 / diagonal if diagonal is not None and np.all(diagonal > 0) else None
            self.diagonal.append(inverse)
            diagonal_for_rows[id(rows)] = inverse
        self.cross = {}
        sparse_blocks = {}
        for i, group in enumerate(self.groups):
            left = group.rows
            for j in range(i):
                right = self.groups[j].rows
                if model._family is None:
                    # V contains all GRM, sibling and residual components,
                    # including diagonal entries when a phenotype is used twice.
                    key = (id(left), id(right))
                    if key not in sparse_blocks:
                        matrix = model.V[left, :][:, right].tocsr()
                        matrix.eliminate_zeros()
                        sparse_blocks[key] = matrix
                        if left is not right:
                            sparse_blocks[key[::-1]] = matrix.T
                    matrix = sparse_blocks[key]
                    if matrix.nnz:
                        self.cross[i, j] = matrix
                    continue
                shared_families = np.empty(0, dtype=np.intp)
                left_codes = right_codes = shared_families
                if model._varcomps[0] > 0:
                    codes = model._family.codes
                    shared_families = np.intersect1d(codes[left], codes[right])
                    if shared_families.size:
                        mapping = np.full(len(model._family.sizes), -1, dtype=np.intp)
                        mapping[shared_families] = np.arange(shared_families.size)
                        left_codes, right_codes = mapping[codes[left]], mapping[codes[right]]
                left_overlap = right_overlap = np.empty(0, dtype=np.intp)
                # Only the marginal transmission and ordinary sibling contrast
                # can share the same called phenotype in a single SNP fit.
                if group.transmission_rows is not None and group.columns == 2 and j == self.sibling_group:
                    _, left_overlap, right_overlap = np.intersect1d(left, right, assume_unique=True,
                                                                    return_indices=True)
                if shared_families.size or left_overlap.size:
                    self.cross[i, j] = _FamilyCrossCovariance(left_codes, right_codes, len(shared_families),
                                                              left_overlap, right_overlap)
        self.use_weights = [any(i in pair for pair in self.cross) for i in range(len(self.groups))]

    def _factor(self, rows, diagonal):
        factor = self.model._factor_for_rows(rows) if diagonal is None else _DiagonalFactor(diagonal)
        z = _robust_nuisance_basis(self.model.Z[rows] if self.model.has_covar else None, len(rows))
        return factor, *_precision_terms(factor, self.model.y[rows], z)

    def fit(self, gts, sibling_transmissions=None, sibling_joint=None, imputed_predictors=None):
        """Fit marginal or joint origin contrasts for the compact one-parent sibling sample.

        The optional arrays use model-row order restricted to eligible one-parent
        sibship probands, followed by predictor and SNP axes. The marginal
        predictors are [transmitted first allele, typed parent dosage]. The
        joint predictors are [offspring dosage, typed parent dosage, mean
        other-parent allele across at least two confidently labeled genotyped
        siblings including the proband].
        A missing joint predictor invokes the marginal fallback for that person
        at that SNP. Ordinary sibling regressions use zero-parent probands
        and one-parent probands for whom the joint contrast is unavailable.
        """
        size = gts.shape[-1]
        if self.n_transmission_rows or sibling_transmissions is not None:
            expected = (self.n_transmission_rows, 2, size)
            if sibling_transmissions is None or sibling_transmissions.shape != expected:
                raise ValueError(f'Expected sibling transmission predictors with shape {expected}')
        if sibling_joint is not None and sibling_joint.shape != (self.n_transmission_rows, 3, size):
            raise ValueError('Expected three joint sibling predictors for each eligible proband and SNP')
        joint = sibling_joint is not None and self.n_transmission_rows > 0
        if self.joint != joint:
            self._prepare(joint)
        alpha, variance = np.full(size, np.nan), np.full(size, np.nan)
        width = max(1, min(256, (32 << 20) // (24 * self.model.n)))
        for start in range(0, size, width):
            block = gts[..., start:start + width]
            count = block.shape[-1]
            joint_complete = None
            if joint:
                joint_complete = np.isfinite(sibling_joint[..., start:start + count]).all(axis=1)
                joint_complete &= np.isfinite(sibling_transmissions[..., start:start + count]).all(axis=1)
            effects = np.full((count, len(self.groups)), np.nan)
            covariance = np.zeros((count, len(self.groups), len(self.groups)))
            weights = []
            for i, group in enumerate(self.groups):
                rows = group.rows
                use_weights = self.use_weights[i]
                if group.imputed_group is not None:
                    design = imputed_predictors[group.imputed_group][..., start:start + count]
                elif group.transmission_rows is None:
                    design = block[rows, :group.columns, :]
                elif group.columns == 3:
                    design = sibling_joint[group.transmission_rows, :, start:start + count]
                else:
                    design = sibling_transmissions[group.transmission_rows, :, start:start + count]
                if joint and group.transmission_rows is not None and group.columns == 3:
                    complete = joint_complete[group.transmission_rows]
                else:
                    complete = np.isfinite(design).all(axis=1)
                    if joint and i == self.sibling_group:
                        complete[self.supplemental_in_sibship] &= ~joint_complete
                    elif joint and group.transmission_rows is not None:
                        complete &= ~joint_complete[group.transmission_rows]
                any_calls = complete.any(axis=0)
                if not any_calls.any():
                    weights.append(None)
                    continue
                complete_loci = complete.all(axis=0)
                group_weights = np.zeros((len(rows), count)) if use_weights else None
                weights.append(group_weights)
                if complete_loci.any():
                    if self.factors[i] is None:
                        self.factors[i] = self._factor(rows, self.diagonal[i])
                    x = design if complete_loci.all() else design[..., complete_loci]
                    a, v, w = _fit_gls_batch(x, *self.factors[i], return_weights=use_weights, direct_only=True)
                    effects[complete_loci, i] = a[:, 0]
                    covariance[complete_loci, i, i] = v[:, 0, 0]
                    if use_weights:
                        group_weights[:, complete_loci] = w
                # At a partially called SNP, invert the covariance submatrix for
                # the called observations. Subsetting the full precision would
                # condition on the excluded phenotypes.
                partial = np.flatnonzero(~complete_loci & any_calls)
                first = 0
                while first < len(partial):
                    locus = partial[first]
                    end = first + 1
                    while (end < len(partial) and partial[end] == partial[end - 1] + 1 and
                           np.array_equal(complete[:, locus], complete[:, partial[end]])):
                        end += 1
                    span = slice(locus, partial[end - 1] + 1)
                    valid = np.flatnonzero(complete[:, locus])
                    # Joint eligibility may select the same subset, e.g. all
                    # zero-parent sibs, across many SNPs. Solve those columns
                    # together, caching a single subset factor across batches.
                    cached = self.last_subset[i]
                    if cached is None or not np.array_equal(cached[0], valid):
                        d = self.diagonal[i]
                        cached = self.last_subset[i] = (valid, self._factor(rows[valid], None if d is None else d[valid]))
                    a, v, w = _fit_gls_batch(design[valid, :, span], *cached[1],
                                             return_weights=use_weights, direct_only=True)
                    effects[span, i] = a[:, 0]
                    covariance[span, i, i] = v[:, 0, 0]
                    if use_weights:
                        group_weights[valid, span] = w
                    first = end
            for (i, j), cross in self.cross.items():
                if not (np.isfinite(effects[:, i]) & np.isfinite(effects[:, j])).any():
                    continue
                if self.model._family is None:
                    cov = np.einsum('ij,ij->j', weights[i], cross @ weights[j])
                else:
                    cov = np.zeros(count)
                    if cross.n_families:
                        a = _group_columns(weights[i], cross.left_codes, cross.n_families)
                        b = _group_columns(weights[j], cross.right_codes, cross.n_families)
                        cov += self.model._varcomps[0] * np.einsum('ij,ij->j', a, b)
                    if cross.left_overlap.size:
                        a = weights[i][cross.left_overlap]
                        b = weights[j][cross.right_overlap]
                        cov += (self.model._varcomps[-1] + self.model.jitter) * np.einsum('ij,ij->j', a, b)
                covariance[:, i, j] = covariance[:, j, i] = cov
            for locus in range(count):
                active = np.flatnonzero(np.isfinite(effects[locus]))
                if active.size == 1:
                    i = active[0]
                    alpha[start + locus] = effects[locus, i]
                    variance[start + locus] = covariance[locus, i, i]
                elif active.size:
                    combine = _combine_overlapping_effects if active[-1] >= self.n_baseline else _combine_direct_effects
                    alpha[start + locus], variance[start + locus] = combine(
                        effects[locus, active], covariance[locus][np.ix_(active, active)])
        return alpha[:, None], variance[:, None, None], np.sqrt(variance[:, None])


class LinearMixedModel:
    """
    Wrapper of data and functions that compute estimates of variance components or SNP effects.
    Core functions: fit_snp_eff, robust_est, sib_diff_est
    """
    # logger = logger.getChild(__qualname__)


    def __init__(self, y: np.ndarray, 
                 varcomp_arr_lst: Sequence[Tuple[np.ndarray, np.ndarray, np.ndarray]],
                 varcomps: Sequence[float] = None,
                 covar_X: np.ndarray = None,
                 add_intercept: bool = False,
                 add_jitter: bool = False,
                 drop_collinear_covariates: bool = False, *,
                 family_labels: np.ndarray | None = None) -> None:
        """Initialize a LinearMixedModel instance.

        Args:
            y (np.ndarray): 1-d array phenotpye
            varcomp_arr_lst (Sequence[np.ndarray, ...]): a Sequence of arbitrary length, holding variance component matrices, excluding the residual variance matrix.
            varcomps (Sequence[float, ...]): a sequence of variance component parameters.
            covar_X (np.ndarray, optional): 2-d array holding fixed covariates. Defaults to None.
            add_intercept: (bool): a boolean indicating whether to add intercept or not.
            add_jitter: (bool): a boolean indicating whether to add jitter to the diagonal of the covariance matrix or not.
            drop_collinear_covariates: (bool): reduce nuisance covariates to independent columns before fitting.
            family_labels: represent the family covariance implicitly when no
                sparse components are provided.

        Raises:
            ValueError: y should be a 1-d array.
            ValueError: covar_X should be a 2-d array.
            ValueError: Dimensions of y and covar_X do not match.
        """
        if y.ndim != 1:
            raise ValueError('y should be a 1-d array.')
        self.y = np.asarray(y, dtype=float)
        self.n = len(y)
        self.has_covar = add_intercept or covar_X is not None
        if covar_X is not None:
            covar_X = np.asarray(covar_X, dtype=float)
            # logger.info('has covar')
            if covar_X.ndim == 1:
                covar_X = covar_X[:, None]
            if covar_X.ndim != 2:
                raise ValueError('covar_X should be a 1-d or 2-d array.')
            if covar_X.shape[0] != y.shape[0]:
                raise ValueError(
                    f'Dimensions of y and covar_X do not match ({y.shape} and {covar_X.shape}).')
            self.Z  = np.hstack((np.ones((self.n, 1),dtype=covar_X.dtype), covar_X)) if add_intercept else covar_X
            if drop_collinear_covariates and self.Z.shape[1]:
                _, triangular, pivot = qr(self.Z, mode='economic', pivoting=True)
                diagonal = np.abs(np.diag(triangular))
                tolerance = diagonal.max(initial=0) * max(self.Z.shape) * np.finfo(float).eps
                independent = np.sort(pivot[:np.count_nonzero(diagonal > tolerance)])
                self.Z = self.Z[:, independent]
            self.has_covar = self.Z.shape[1] > 0
        elif add_intercept:
            self.Z = np.ones((self.n, 1))
        # self.logger.info(f'#individuals: {self.n}.')
            
        if family_labels is not None and len(family_labels) != self.n:
            raise ValueError('Provide one family label per sample')
        self._family = None
        if family_labels is not None and not len(varcomp_arr_lst):
            self._family = _FamilyPartition(family_labels)
            self._component_mats = None
            self.n_varcomps = 2
            if not self.has_covar:
                self._family_y_sum = np.bincount(self._family.codes, weights=self.y)
                group_means = self._family_y_sum / self._family.sizes
                centered = self.y - group_means[self._family.codes]
                self._family_y_within = centered @ centered
        else:
            self._component_mats = self._build_components(varcomp_arr_lst)
            self.n_varcomps = len(varcomp_arr_lst) + 1
        self.y_var  = self.y.var()
        # self.logger.info(f'Phenotypic variance: {self.y_var}.')
        self.jitter = self.y_var / 1000.0 if add_jitter else 0.0
        if varcomps is not None:
            if len(varcomps) != self.n_varcomps:
                raise ValueError('varcomps and varcomps_arr_lst must have the same length.')
            # _varcomps should be tuple for cached_dependent_property to work
            self._varcomps = tuple(float(value) for value in varcomps)
            if not all(np.isfinite(value) and value >= 0 for value in self._varcomps):
                raise ValueError('Variance components must be finite and nonnegative.')
            self.optimized = True
        else:
            self._varcomps = tuple(
                # self.y.var() if i == self.n_varcomps - 1 else 0. for i in range(self.n_varcomps))
                self.y_var / self.n_varcomps for i in range(self.n_varcomps))
            # self.logger.info(f'init varcomps: {self._varcomps}.')
            self.optimized = False

    @staticmethod
    def _empty_solver_result(sps_mat: csc_matrix, dense_mat: np.ndarray) -> np.ndarray:
        if dense_mat.ndim != 3:
            raise ValueError('dense_mat must be a 3-d array.')
        n1, n2 = sps_mat.shape
        m, n, c = dense_mat.shape
        if n != n2:
            raise ValueError(f'Input dims do not match: {n2} and {n}.')
        out = np.empty((m, n1, c))
        return out
    
    @staticmethod
    def sp_solve_dense3d(sps_mat: csc_matrix,
                         dense_mat: np.ndarray) -> np.ndarray:
        """Compute product of the inverse of given sparse matrix and given 3-d dense array; used for repeated OLS.

        Args:
            sps_mat (csc_matrix): 2-d sparse matrix.
            dense_mat (np.ndarray): 3-d dense array.

        Raises:
            ValueError: dense_mat should be 3-d.
            ValueError: 2nd dimensions of both inputs should match.

        Returns:
            np.ndarray: 3-d dense array.
        """
        return __class__.sp_solve_dense3d_lu(sps_mat, dense_mat)

    @staticmethod
    def sp_solve_dense3d_lu(sps_mat: csc_matrix,
                            dense_mat: np.ndarray) -> np.ndarray:
        """Compute product of the inverse of given sparse matrix and given 3-d dense array using LU; used for repeated OLS.

        Args:
            sps_mat (csc_matrix): 2-d sparse matrix.
            dense_mat (np.ndarray): 3-d dense array.

        Raises:
            ValueError: dense_mat should be 3-d.
            ValueError: 2nd dimensions of both inputs should match.

        Returns:
            np.ndarray: 3-d dense array.
        """
        out = __class__._empty_solver_result(sps_mat, dense_mat)
        lu = splu(sps_mat)
        for i in range(dense_mat.shape[0]):
            out[i, :, :] = lu.solve(np.asarray(dense_mat[i], dtype=float))
        return out
    
    @staticmethod
    def sp_mul_dense3d(sps_mat: csc_matrix,
                       dense_mat: np.ndarray) -> np.ndarray:
        """Compute product of given sparse matrix and given 3-d dense array; used for repeated OLS.

        Args:
            sps_mat (csc_matrix): 2-d sparse matrix.
            dense_mat (np.ndarray): 3-d dense array.

        Raises:
            ValueError: dense_mat should be 3-d.
            ValueError: 2nd dimensions of both inputs should match.

        Returns:
            np.ndarray: 3-d dense array.
        """
        out = __class__._empty_solver_result(sps_mat, dense_mat)
        for i in range(dense_mat.shape[0]):
            out[i, :, :] = sps_mat.dot(dense_mat[i, :, :])
        return out
    
    def _build_sym_mat(self, data: np.ndarray, row_ind: np.ndarray, col_ind: np.ndarray) -> csc_matrix:
        """Build sparse matrix using given lower triangular entries.

        Args:
            data (np.ndarray): data array.
            row_ind (np.ndarray): row indices.
            col_ind (np.ndarray): column indices.

        Returns:
            csc_matrix: symmetric sparse matrix in csc format.
        """
        tril_mat = csc_matrix((data, (row_ind, col_ind)), shape=(self.n, self.n))
        triu_mat = tril(tril_mat, k=-1, format='csc')
        return tril_mat + triu_mat.T

    def _build_components(self, components):
        return tuple(self._build_sym_mat(data, row_ind, col_ind)
                     for data, row_ind, col_ind in components) + (
            csc_matrix((np.ones(self.n), (np.arange(self.n), np.arange(self.n))),
                       shape=(self.n, self.n)),
        )

    @property
    def _varcomp_mats(self):
        if self._component_mats is None:
            partition = self._family
            entries = (partition.sizes * (partition.sizes + 1) // 2).sum()
            rows, cols = _family_coordinates(partition.rows, partition.offsets, entries)
            self._component_mats = self._build_components(((np.ones(entries), rows, cols),))
        return self._component_mats

    @property
    def varcomps(self) -> Tuple[float, ...]:
        """Return optimized variance components.

        Raises:
            ValueError: self.optimized should be True

        Returns:
            Tuple[float, ...]: a tuple of variance components
        """
        if not self.optimized:
            raise ValueError('Variance components are not optimized.')
        return self._varcomps

    @cached_property_depends_on('_varcomps')
    def V(self) -> csc_matrix:
        """Compute V.

        Returns:
            csc_matrix: V in sparse csc format
        """
        # self.logger.debug('Calculating V...')
        varcomps = np.array(self._varcomps, dtype=float)
        varcomps[-1] += self.jitter
        V: csc_matrix = sum(
            varcomps[i] * self._varcomp_mats[i] for i in range(self.n_varcomps)
        )
        return V

    @cached_property_depends_on('_varcomps')
    def V_lu(self) -> SuperLU | _FamilyFactor:
        """Compute sparse LU factorization of V.

        Returns:
            SuperLU: wrapper object holding LU factorization of V
        """
        if self._family is not None:
            sibling, residual = self._varcomps
            return _FamilyFactor(self._family, sibling, residual + self.jitter)
        return splu(self.V)

    @cached_property_depends_on('_varcomps')
    def V_logdet(self) -> float:
        """Compute log determinant of V using LU.

        Returns:
            float: log determinant of V
        """
        factor = self.V_lu
        if isinstance(factor, _FamilyFactor):
            return factor.logdet
        return np.log(np.abs(factor.U.diagonal())).sum()

    @cached_property_depends_on('_varcomps')
    def Vinv_y(self) -> np.ndarray:
        """Compute matrix-vector product of inverse of V and y

        Returns:
            np.ndarray: Vinv_e
        """
        # self.logger.debug('Calculating Vinv_y')
        return self.V_lu.solve(self.y)

    def Vinv_mat(self, dense_mat: np.ndarray) -> np.ndarray:
        """Calculate matrix-matrix product of inverse of V and a dense matrix

        Args:
            dense_mat (np.ndarray): 2-d array in the dense format

        Raises:
            ValueError: dense_mat must be a 2-d array
            ValueError: dimensions of V and dense_mat must match

        Returns:
            np.ndarray: matrix product in the dense format
        """        
        if dense_mat.ndim != 2:
            raise ValueError('dense_mat must be a 2-d array.')
        n, c = dense_mat.shape
        if n != self.n:
            raise ValueError(f'Input dims do not match: {self.n} and {n}.')
        return self.V_lu.solve(np.asarray(dense_mat, dtype=float))

    @cached_property_depends_on('_varcomps')
    def Vinv_Z(self):
        return self.Vinv_mat(self.Z)

    @cached_property_depends_on('_varcomps')
    def Vinv_e(self) -> np.ndarray:
        """Compute matrix-vector product of inverse of V and one-vector

        Returns:
            np.ndarray: Vinv_e
        """
        # self.logger.debug('Calculating V_inv_e')
        e = np.ones(self.n)
        return self.V_lu.solve(e)

    @cached_property_depends_on('_varcomps')
    def Vinv_varcomp_mats(self) -> Tuple[csc_matrix, ...]:
        """Compute matrix multiplications of inverse of V and all variance component matrices.

        Returns:
            Tuple[csc_matrix, ...]: a tuple holding all Vinv_varcomp_mat
        """
        # self.logger.debug('Calculating V_inv_varcomp_mats...')
        return tuple(self.Vinv_mat(matrix.toarray()) for matrix in self._varcomp_mats)

    @cached_property_depends_on('_varcomps')
    def P_attrs(self) -> GradHessComponents:
        """Compute ingredients for gradient and hessian (Vinv_y, Vinv_varcomp_mats).

        Returns:
            GradHessComponents: a NameTuple holding the computation results
        """
        # self.logger.debug('Calculating P_mats...')
        if self.has_covar:
            P_comp = self.Vinv_Z @ solve(self.Z.T @ self.Vinv_Z, self.Vinv_Z.T)
        else:
            P_comp = np.outer(
                self.Vinv_e, self.Vinv_e) / (np.ones(self.n) @ self.Vinv_e)
        P_y = self.Vinv_y - P_comp @ self.y
        P_varcomp_mats = tuple(
            self.Vinv_varcomp_mats[i] - P_comp @ self._varcomp_mats[i] for i in range(self.n_varcomps))
        return GradHessComponents(P_y=P_y, P_varcomp_mats=P_varcomp_mats)

    @cached_property_depends_on('_varcomps')
    def grad(self) -> np.ndarray:
        """Compute gradient.

        Returns:
            np.ndarray: 1-d array of gradient
        """
        if self._family is not None:
            return self._family_reml[1]
        P_y = self.P_attrs.P_y
        grad = -0.5 * np.array(
            [
                P_mat.diagonal().sum() - self.y @ P_mat @ P_y for P_mat in self.P_attrs.P_varcomp_mats
            ]
        )
        return grad if self.has_covar else grad / self.n

    @cached_property_depends_on('_varcomps')
    def hessian(self) -> np.ndarray:
        """Compute hessian.

        Returns:
            np.ndarray: 2-d n_varcomps-by-n_varcomps array
        """
        if self._family is not None:
            design = self.Z if self.has_covar else np.ones((self.n, 1))
            py, projection = _precision_terms(self.V_lu, self.y, design)
            sums = np.bincount(self._family.codes, weights=py)
            effects = np.column_stack((sums[self._family.codes], py))
            precision_effects = self.V_lu.solve(effects)
            z, projected_z = projection
            precision_effects -= projected_z @ (z.T @ precision_effects)
            information = .5 * (effects.T @ precision_effects)
            return information if self.has_covar else information / self.n
        hessian = np.empty((self.n_varcomps, self.n_varcomps))
        P_y = self.P_attrs.P_y
        for i in range(self.n_varcomps):
            for j in range(self.n_varcomps):
                hessian[i, j] = self.y @ self.P_attrs.P_varcomp_mats[i] @ self.P_attrs.P_varcomp_mats[j] @ P_y
        return 0.5 * hessian if self.has_covar else 0.5 * hessian / self.n

    @cached_property_depends_on('_varcomps')
    def reml_loglik(self) -> float:
        """Compute REML log likelihood

        Returns:
            float: REML log likelihood
        """
        if self._family is not None:
            return self._family_reml[0]
        if self.has_covar:
            ZT_Vinv_Z = self.Z.T @ self.Vinv_Z
            xx_ = solve(ZT_Vinv_Z, self.Vinv_Z.T.dot(self.y)) # @ self.y
            # P_comp: np.ndarray = self.Vinv_Z @ xx_
            # P_y: np.ndarray = self.Vinv_y - P_comp @ self.y
            P_y = self.Vinv_y - self.Vinv_Z @ xx_
            _, logdet_ZT_Vinv_Z = slogdet(ZT_Vinv_Z)
            return -0.5 * (self.V_logdet + logdet_ZT_Vinv_Z + self.y @ P_y)
        else:
            e = np.ones(self.n)
            yT_Vinv_y = self.y @ self.Vinv_y
            eT_Vinv_e = e @ self.Vinv_e
            eT_Vinv_y = e @ self.Vinv_y
            logdet_eT_Vinv_e = np.log(np.ones(self.n) @ self.Vinv_e)
            return -0.5 * (self.V_logdet + logdet_eT_Vinv_e + yT_Vinv_y - eT_Vinv_y ** 2 / eT_Vinv_e) / self.n

    @cached_property_depends_on('_varcomps')
    def _family_reml(self):
        factor = self.V_lu
        partition, sizes, weight = self._family, self._family.sizes, factor.mean_precision
        mean_trace = weight.sum() + factor.within_count * factor.within_precision
        family_trace = sizes @ weight
        if not self.has_covar:
            totals, within = self._family_y_sum, self._family_y_within
            mean = (weight @ totals) / family_trace
            centered_sum = totals - sizes * mean
            between = (centered_sum ** 2 / sizes) @ weight
            likelihood = -.5 * (factor.logdet + np.log(family_trace)
                               + between + factor.within_precision * within) / self.n
            square_weight = np.square(weight)
            quadratic = centered_sum ** 2 * square_weight
            trace = np.array([family_trace - (sizes ** 2) @ square_weight / family_trace,
                              mean_trace - sizes @ square_weight / family_trace])
            quad = np.array([quadratic.sum(),
                             np.sum(quadratic / sizes) + factor.within_precision ** 2 * within])
            return likelihood, .5 * (quad - trace) / self.n

        precision_z = factor.solve(self.Z)
        information = self.Z.T @ precision_z
        logdet_information = slogdet(information)[1]
        inverse = np.linalg.inv(information)
        precision_y = factor.solve(self.y)
        py = precision_y - precision_z @ (inverse @ (self.Z.T @ precision_y))
        grouped_z = np.column_stack([
            np.bincount(partition.codes, weights=z) for z in precision_z.T
        ])
        grouped_y = np.bincount(partition.codes, weights=py)
        trace = np.array([family_trace - np.trace(inverse @ (grouped_z.T @ grouped_z)),
                          mean_trace - np.trace(inverse @ (precision_z.T @ precision_z))])
        quad = np.array([grouped_y @ grouped_y, py @ py])
        likelihood = -.5 * (factor.logdet + logdet_information + self.y @ py)
        return likelihood, .5 * (quad - trace)

    def dense_reml_loglik(self, method: Literal['chol', 'cg'] = 'cg') -> float:
        """Evaluate the REML log likelihood using dense Cholesky or CG solves."""
        design = self.Z if self.has_covar else np.ones((self.n, 1))
        V = self.V.toarray()
        rhs = np.column_stack((self.y, design))
        if method == 'chol':
            factor = cho_factor(V)
            logdet_V = 2 * np.log(np.diag(factor[0])).sum()
            precision = cho_solve(factor, rhs)
        elif method == 'cg':
            _, logdet_V = slogdet(V)
            precision = np.empty_like(rhs)
            for i, column in enumerate(rhs.T):
                precision[:, i], status = cg(self.V, column, atol=0, rtol=1e-10)
                if status != 0:
                    raise RuntimeError(f'Conjugate gradient failed with status {status}.')
        else:
            raise ValueError(f'Unknown REML solver {method!r}')
        precision_y, precision_design = precision[:, 0], precision[:, 1:]
        information = design.T @ precision_design
        _, logdet_information = slogdet(information)
        projection = precision_y - precision_design @ solve(information, design.T @ precision_y)
        likelihood = -0.5 * (logdet_V + logdet_information + self.y @ projection)
        return likelihood if self.has_covar else likelihood / self.n

    def grid_search_reml(self) -> None:
        """Perform grid search on variance component parameters.
        """
        if self.optimized:
            print('WARNING: variance components are already optimized.')
        upper = self.y_var - self.jitter
        if not np.isfinite(upper) or upper <= 0:
            raise ValueError('Variance component estimation requires a nonconstant, finite phenotype.')
        max_loglik = float('-inf')
        max_sigma = None
        possible_values = np.linspace(0, upper, 101)
        for sigma in product(possible_values, repeat=self.n_varcomps - 1):
            if sum(sigma) > upper:
                continue
            self._varcomps = sigma + (upper - sum(sigma),)
            try:
                likelihood = self.reml_loglik
            except RuntimeError:
                # A zero residual component may make the covariance singular.
                continue
            if likelihood > max_loglik:
                max_loglik = likelihood
                max_sigma = self._varcomps
        if max_sigma is None:
            raise ValueError('No estimable variance components on the REML grid.')
        self._varcomps = max_sigma
        self.optimized = True

    def ai_reml(self) -> None:
        """Perform AI-REML algorithm to obtain maximum likelihood estimates of variance components.
        """
        if self.optimized:
            # self.logger.warning('Variance components are already optimized.')
            print('WARNING: variance components are already optimized.')
        previous = -np.inf
        best_likelihood = -np.inf
        best_components = self._varcomps
        for _ in range(50):
            likelihood = self.reml_loglik
            if likelihood > best_likelihood:
                best_likelihood, best_components = likelihood, self._varcomps
            if abs(likelihood - previous) < 1e-4:
                break
            previous = likelihood
            step = solve(self.hessian, self.grad)
            self._varcomps = tuple(np.maximum(np.asarray(self._varcomps) + step, self.y_var * 1e-5))
        self._varcomps = best_components
        self.optimized = True

    def scipy_optimize(self) -> None:
        """Perform LBFGS-B to optimize variance components.
        """
        if self.optimized:
            print('WARNING: variance components are already optimized.')
        yvar = self.y_var
        if not np.isfinite(yvar) or yvar <= 0:
            raise ValueError('Variance component estimation requires a nonconstant, finite phenotype.')

        def nll(components):
            self._varcomps = tuple(components)
            if self._family is not None:
                value, gradient = self._family_reml
                return -value, -gradient
            return -self.reml_loglik

        minimum = yvar * 1e-5
        bounds = [(minimum, yvar)] * self.n_varcomps
        initial = self._varcomps
        result = minimize(nll, x0=initial, method='L-BFGS-B', bounds=bounds,
                          jac=self._family is not None)
        if not result.success and self.n_varcomps > 2:
            # Keep the component array aligned with the inputs when a boundary term is dropped.
            eligible = np.flatnonzero(result.x[:-1] <= minimum * 1.01)
            for index in eligible:
                retry_bounds = bounds.copy()
                retry_bounds[index] = (0., 0.)
                candidate = minimize(nll, x0=result.x, method='L-BFGS-B', bounds=retry_bounds)
                if candidate.success:
                    print(f'WARNING: variance component {index} was fixed at zero.')
                    result = candidate
                    break
        if not result.success:
            self._varcomps = initial
            raise ValueError(f'Scipy minimize failed: {result.message}')
        self._varcomps = tuple(result.x)
        self.optimized = True

    def fit_snps_eff(self, gts: np.ndarray, standard_gwas: bool = False) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Perform repeated OLS to estimate SNP effects and sampling variance-covariance.

        Args:
            gts (np.ndarray): 3-d array of genetic data.

        Returns:
            Tuple[np.ndarray, np.ndarray, np.ndarray]: 3 arrays of SNP effects, covarinaces and standard errors.
        """
        if gts.ndim != 3 or gts.shape[0] != self.n:
            raise ValueError('Size of genotype matrix does not match phenotype.')
        if standard_gwas:
            gts = gts[:, :1, :]
        if self._family is None:
            precision_y, projection = self._snp_precision_terms
            alpha, covariance, _ = _fit_gls_batch(gts, self.V_lu, precision_y, projection)
        else:
            alpha, covariance = _fit_family_gls(gts, self.V_lu, *self._family_snp_terms)
        return alpha, covariance, np.sqrt(np.diagonal(covariance, axis1=1, axis2=2))

    @cached_property_depends_on('_varcomps')
    def _family_snp_terms(self):
        factor = self.V_lu
        precision_y = factor.solve(self.y)
        if not self.has_covar:
            return precision_y, np.empty((self.n, 0)), None
        precision_z = factor.solve(self.Z)
        inverse = np.linalg.pinv(self.Z.T @ precision_z, hermitian=True)
        precision_y -= precision_z @ (inverse @ (self.Z.T @ precision_y))
        return precision_y, precision_z, inverse

    @cached_property_depends_on('_varcomps')
    def _snp_precision_terms(self):
        return _precision_terms(self.V_lu, self.y, self.Z if self.has_covar else None)

    def _factor_for_rows(self, rows):
        if self._family is not None:
            sibling, residual = self._varcomps
            partition = _FamilyPartition(self._family.codes[rows])
            return _FamilyFactor(partition, sibling, residual + self.jitter)
        return splu(self.V[rows, :][:, rows])

    def robust_est(self, G: gtarray, G_sib: gtarray | None, transmitted=None):
        """Combine full-parent, sibling and certified one-parent direct effects.

        The transmission matrix contains the typed parent's transmitted allele
        for one-parent rows, in cohort order, or NaN for an unresolved origin.
        A three-allele count alone does not identify which allele was inherited.
        """
        if G.shape[0] != self.n or (G_sib is not None and not np.array_equal(G.sid, G_sib.sid)):
            raise ValueError('Genotype matrices must match the phenotype and SNPs.')
        alpha = np.full(G.shape[-1], np.nan)
        variance = np.full_like(alpha, np.nan)
        sibling_rows = (np.full(self.n, -1) if G_sib is None else
                        np.array([G_sib.id_dict.get(iid, -1) for iid in G.ids]))
        typed = G.par_status == 0
        duos = np.flatnonzero(typed.sum(axis=1) == 1)
        parent_column = np.where(typed[duos, 0], 1, 2)
        if transmitted is not None and transmitted.shape != (len(duos), G.shape[-1]):
            raise ValueError('Expected one transmitted allele per one-parent proband and SNP')
        genotypes = G.gts.filled(np.nan)
        siblings = None if G_sib is None else G_sib.gts.filled(np.nan)
        group_models = [None] * 4
        for s in range(G.shape[-1]):
            count = G.num_obs_par_al[:, s]
            x = genotypes[:, :, s]
            both = np.flatnonzero(count == 4)
            groups = [(both, x[both])]
            use_sibs = (count == 3) & (sibling_rows >= 0)
            duo_groups = []
            if transmitted is not None:
                t = transmitted[:, s]
                g, parent, u, valid = certified_duo_predictors(
                    x[duos, 0], x[duos, parent_column], t, count[duos])
                use_sibs[duos[valid]] = False
                for column in (1, 2):
                    keep = valid & (parent_column == column)
                    duo_groups.append((duos[keep], np.column_stack((g[keep], parent[keep], u[keep]))))
            sib = np.flatnonzero(use_sibs)
            if len(sib):
                groups.append((sib, siblings[sibling_rows[sib], :, s]))
            else:
                groups.append((sib, None))
            groups.extend(duo_groups)
            estimates = []
            weights = np.zeros((self.n, len(groups)))
            for i, (rows, design) in enumerate(groups):
                if not len(rows):
                    continue
                complete = np.all(np.isfinite(design), axis=1)
                if not complete.all():
                    rows, design = rows[complete], design[complete]
                if len(rows) < 2:
                    continue
                cached = group_models[i]
                if cached is None or not np.array_equal(rows, cached[0]):
                    z = _robust_nuisance_basis(self.Z[rows] if self.has_covar else None, len(rows))
                    lu = self._factor_for_rows(rows)
                    precision_y, projection = _precision_terms(lu, self.y[rows], z)
                    cached = group_models[i] = (rows, lu, precision_y, projection)
                _, lu, precision_y, projection = cached
                coef, _, influence = _fit_gls_batch(
                    design[..., None], lu, precision_y, projection, return_weights=True, direct_only=True)
                if np.isfinite(coef[0, 0]):
                    weights[rows, len(estimates)] = influence[:, 0]
                    estimates.append(coef[0, 0])
            if estimates:
                weights = weights[:, :len(estimates)]
                if self._family is None:
                    covariance = weights.T @ (self.V @ weights)
                else:
                    sibling, residual = self._varcomps
                    totals = _group_columns(weights, self._family.codes, len(self._family.sizes))
                    covariance = (residual + self.jitter) * (weights.T @ weights) + sibling * (totals.T @ totals)
                alpha[s], variance[s] = _combine_direct_effects(estimates, covariance)
        return alpha[:, None], variance[:, None, None], np.sqrt(variance[:, None])

    def sib_diff_est(self, gts: np.ndarray):
        """
        Perform the sib-difference estimator
        """
        if gts.ndim != 3 or gts.shape[1] != 2:
            raise ValueError('Second dimension of the genotype matrix for the sib-difference estimator should be of size 2.')
        alpha, covariance, ses = self.fit_snps_eff(gts)
        return alpha[:, :1], covariance[:, :1, :1], ses[:, :1]

    def trios_sibs_est(self, gts: np.ndarray,
                       complete_trios_inds: np.ndarray,
                       sibs_inds: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Perform default regression on trios and sib-pairs.

        Args:
            gts (np.ndarray): 3-d array of genetic data.

        Returns:
            Tuple[np.ndarray, np.ndarray, np.ndarray]: 3 arrays of SNP effects, covarinaces and standard errors.
        """
        if gts.ndim != 3 or gts.shape[0] != self.n:
            raise ValueError('Size of genotype matrix does not match phenotype.')
        loci = gts.shape[2]
        trios = np.asarray(complete_trios_inds)
        siblings = np.asarray(sibs_inds)
        groups, cross_covariance = self._trio_group_factors(trios, siblings, gts.shape[1])
        alpha = np.full(loci, np.nan)
        variance = np.full(loci, np.nan)
        block_size = max(1, min(256, (32 * 1024 ** 2) // (8 * self.n * gts.shape[1])))
        for start in range(0, loci, block_size):
            block = slice(start, start + block_size)
            estimates, variances, weights = [], [], []
            for indices, predictors, lu, precision_y, projection in groups:
                coef, covariance, first_weights = _fit_gls_batch(
                    gts[indices, :predictors, block], lu, precision_y, projection, return_weights=True)
                estimates.append(coef[:, 0])
                variances.append(covariance[:, 0, 0])
                weights.append(first_weights)
            a, b = variances
            only_trios = np.isfinite(a) & ~np.isfinite(b)
            only_sibs = ~np.isfinite(a) & np.isfinite(b)
            alpha[block][only_trios], variance[block][only_trios] = estimates[0][only_trios], a[only_trios]
            alpha[block][only_sibs], variance[block][only_sibs] = estimates[1][only_sibs], b[only_sibs]
            both = np.flatnonzero(np.isfinite(a) & np.isfinite(b))
            a, b = a[both], b[both]
            if self._family is None:
                cross = np.einsum('ij,ij->j', weights[0][:, both], cross_covariance @ weights[1][:, both])
            else:
                first, second, n_shared = cross_covariance
                sib_component = self._varcomps[0]
                cross = np.zeros(len(both))
                if n_shared and sib_component > 0:
                    t_sum = _group_columns(weights[0], first, n_shared)
                    s_sum = _group_columns(weights[1], second, n_shared)
                    cross = sib_component * np.einsum('ij,ij->j', t_sum[:, both], s_sum[:, both])
            # Closed-form minimum-variance weights for a two-estimate meta-analysis.
            determinant = a * b - cross * cross
            denominator = a + b - 2 * cross
            valid = (determinant > 0) & (denominator > 0)
            combined = both[valid]
            w = (b[valid] - cross[valid]) / denominator[valid]
            alpha[start + combined] = w * estimates[0][combined] + (1 - w) * estimates[1][combined]
            variance[start + combined] = determinant[valid] / denominator[valid]
        return alpha[:, None], variance[:, None, None], np.sqrt(variance[:, None])

    def _trio_group_factors(self, trios, siblings, predictors):
        cached = self.__dict__.get('_last_trio_groups')
        key = self._varcomps, predictors
        if cached is not None:
            previous, previous_trios, previous_sibs, result = cached
            if previous == key and np.array_equal(previous_trios, trios) and np.array_equal(previous_sibs, siblings):
                return result
        groups = []
        for indices, columns in ((trios.copy(), predictors), (siblings.copy(), 2)):
            z = self.Z[indices] if self.has_covar else np.ones((len(indices), 1))
            factor = self._factor_for_rows(indices)
            py, projection = _precision_terms(factor, self.y[indices], z)
            groups.append((indices, columns, factor, py, projection))
        if self._family is None:
            cross = self.V[trios, :][:, siblings]
        else:
            codes = self._family.codes
            n_groups = len(self._family.sizes)
            first, second = codes[trios], codes[siblings]
            shared = np.flatnonzero((np.bincount(first, minlength=n_groups) > 0) &
                                   (np.bincount(second, minlength=n_groups) > 0))
            mapping = np.full(n_groups, -1, dtype=np.intp)
            mapping[shared] = np.arange(len(shared))
            cross = mapping[first], mapping[second], len(shared)
        result = groups, cross
        self._last_trio_groups = key, groups[0][0], groups[1][0], result
        return result
