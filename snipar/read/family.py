"""Reusable integer gathers for building a genotype design from variant blocks."""

from typing import NamedTuple

import h5py
import numpy as np
from numba import njit, prange


class NoEligibleFamilySamples(ValueError):
    """No phenotyped proband can contribute to the requested family design."""


class IdIndex:
    """Sorted ID lookup with compact row indices and last-occurrence semantics."""

    def __init__(self, ids):
        ids = np.asarray(ids, dtype=str)
        self.rows = None
        if ids.size > 1 and np.any(ids[:-1] > ids[1:]):
            rows = np.argsort(ids, kind='stable')
            self.keys = ids[rows]
            self.rows = rows.astype(_index_dtype(len(ids)), copy=False)
        else:
            self.keys = ids

    def lookup(self, ids):
        ids = np.asarray(ids, dtype=str)
        result = np.full(ids.shape, -1, dtype=_index_dtype(self.keys.size))
        if self.keys.size:
            pos = np.searchsorted(self.keys, ids, side='right') - 1
            np.maximum(pos, 0, out=pos)
            same = self.keys[pos] == ids
            result[same] = pos[same] if self.rows is None else self.rows[pos[same]]
        return result


def _index_dtype(size):
    return np.int32 if size <= np.iinfo(np.int32).max else np.int64


class SamplePlan(NamedTuple):
    ids: np.ndarray
    fams: np.ndarray
    observed: np.ndarray
    imputed: np.ndarray
    genotype_rows: np.ndarray
    parent_status: np.ndarray
    sibling_members: np.ndarray
    member_offsets: np.ndarray
    sibling_targets: np.ndarray
    target_offsets: np.ndarray
    trio_count: int
    parsum: bool
    sib: bool
    sib_diff: bool
    trios_sibs: bool
    file_n_observed: int
    robust_design: np.ndarray = None
    sibling_parent_roles: np.ndarray = None
    joint_pairs: np.ndarray = None
    joint_offsets: np.ndarray = None
    joint_targets: np.ndarray = None

    @property
    def n_components(self):
        if self.sib_diff:
            return 2
        if self.trios_sibs:
            return 3
        return 3 + int(self.sib) - int(self.parsum)


def _siblings(pedigree, observed_ids, pedigree_index):
    """Assign eligible observed relatives to family groups, using the pedigree's sibling rules."""
    rows = pedigree_index.lookup(observed_ids)
    genotyped = np.flatnonzero(rows >= 0)
    rows = rows[genotyped]
    _, first, codes, sizes = np.unique(pedigree[rows, 0], return_index=True,
                                       return_inverse=True, return_counts=True)
    viable = sizes > 1
    anchor = rows[first[codes]]
    for parent in (2, 3):
        conflict = pedigree[rows, parent] != pedigree[anchor, parent]
        viable[codes[conflict]] = False
    groups = np.full(len(observed_ids), -1, dtype=_index_dtype(len(viable)))
    keep = viable[codes]
    groups[genotyped[keep]] = codes[keep]
    return groups, len(viable)


def _remap_rows(rows, sample_count):
    index = np.empty(sample_count, dtype=_index_dtype(sample_count))
    index[rows] = np.arange(len(rows), dtype=index.dtype)
    return index


_MISSING_PARENT_IDS = ('0', 'NA', 'N/A', '.', '')
IMPUTED_SIBSHIP = -1
TRIO, SIBSHIP, PATERNAL_DUO, MATERNAL_DUO = range(4)
ROBUST_DESIGNS = ('trio', 'sibship', 'paternal duo', 'maternal duo')


def observed_family_rows(pedigree, observed_ids, ids, phased):
    """Find probands, the genotyped members of their sibships and their parents."""
    pedigree = np.asarray(pedigree, dtype=str)
    if pedigree.ndim != 2 or pedigree.shape[1] < 4:
        raise ValueError('Observed family analysis requires family, individual, paternal and maternal IDs')
    pedigree = pedigree[:, :4]
    if np.unique(pedigree[:, 1]).size != len(pedigree):
        raise ValueError('Pedigree individual IDs must be unique for observed family analysis')
    observed = IdIndex(observed_ids)
    rows = observed.lookup(pedigree[:, 1])
    present = rows >= 0
    pedigree, rows = pedigree[present], rows[present]
    parents = observed.lookup(pedigree[:, 2:4])
    missing = np.isin(pedigree[:, 2:4], _MISSING_PARENT_IDS)
    parents[missing] = -1

    keys = pedigree[:, [0, 2, 3]]
    keys[:, 1:][missing] = '0'
    _, sibships, counts = np.unique(keys, axis=0, return_inverse=True, return_counts=True)
    # An observed parent with unspecified parents can have the offspring's FID.
    # Such pedigree records should not assign the two parents to a sibship.
    lookup = IdIndex(pedigree[:, 1])
    parent_records = lookup.lookup(pedigree[:, 2:4])
    child, role = np.nonzero((parents >= 0) & (parent_records >= 0))
    parents_in_pedigree = parent_records[child, role]
    same_fid = pedigree[child, 0] == pedigree[parents_in_pedigree, 0]
    unassigned_parents = np.unique(parents_in_pedigree[same_fid & missing[parents_in_pedigree].all(axis=1)])
    np.add.at(counts, sibships[unassigned_parents], -1)
    sibships[unassigned_parents] = -1
    sibships[(sibships >= 0) & (counts[sibships] < 2)] = -1

    n_observed = (parents >= 0).sum(axis=1)
    selected = (n_observed >= (1 if phased else 2)) | (sibships >= 0)
    if ids is not None:
        selected &= np.isin(pedigree[:, 1], ids)
    cohort = np.flatnonzero(selected)
    sib_members = np.flatnonzero((sibships >= 0) & np.isin(sibships, sibships[cohort]))
    return (pedigree[cohort], rows[cohort], parents[cohort], rows[sib_members],
            sibships[sib_members], sibships[cohort])


def observed_robust_plan(ped, observed_ids, ids, *, select_only=False, sibling_transmissions=True,
                         sibling_transmission_model='joint', imputed_ids=None):
    """Assign primary designs and index genotyped relatives needed for transmission contrasts."""
    if sibling_transmission_model not in ('joint', 'overlap'):
        raise ValueError('Sibling transmission model must be joint or overlap')
    cohort, children, parents, members, member_groups, groups = observed_family_rows(
        ped, observed_ids, ids, phased=True)
    if not len(cohort):
        raise ValueError('No genotyped probands with genotyped parents or siblings for observed robust GWAS')
    # Keep the model order across chromosomes even if the family design changes.
    if ids is not None:
        order = np.argsort(IdIndex(ids).lookup(cohort[:, 1]))
        cohort, children, parents, groups = (a[order] for a in (cohort, children, parents, groups))
    present = parents >= 0
    design = np.where(present.all(axis=1), TRIO, np.where(groups >= 0, SIBSHIP,
                      np.where(present[:, 0], PATERNAL_DUO, MATERNAL_DUO))).astype(np.int8)
    if select_only:
        return cohort[:, 1], cohort[:, 0]

    if imputed_ids is not None:
        # These rows retain the offspring dosage for cohort-wide frequency/QC.
        # Their parental and sibling designs come from the imputation reader.
        route = np.isin(cohort[:, 1], imputed_ids)
        design[route] = IMPUTED_SIBSHIP
        parents[route] = -1

    targets = np.flatnonzero(design == SIBSHIP)
    targets = targets[np.argsort(groups[targets], kind='stable')]
    group_ids, n_targets = np.unique(groups[targets], return_counts=True)
    keep_members = np.isin(member_groups, group_ids)
    members, member_groups = members[keep_members], member_groups[keep_members]
    member_order = np.argsort(member_groups, kind='stable')
    members, member_groups = members[member_order], member_groups[member_order]
    _, n_members = np.unique(member_groups, return_counts=True)

    sibling_parent_roles = None
    if sibling_transmissions:
        # Roles are in phenotype order, independent of sibling-member sorting.
        one_parent = (design == SIBSHIP) & present.any(axis=1)
        if one_parent.any():
            sibling_parent_roles = np.full(len(cohort), -1, dtype=np.int8)
            sibling_parent_roles[one_parent] = np.where(present[one_parent, 0], PATERNAL_DUO, MATERNAL_DUO)
    else:
        parents[targets] = -1
    present = parents >= 0
    dtype = _index_dtype(len(observed_ids))
    observed = np.unique(np.concatenate((children, parents[present], members))).astype(dtype, copy=False)
    local = _remap_rows(observed, len(observed_ids))
    rows = np.full((len(cohort), 3), -1, dtype=dtype)
    rows[:, 0] = local[children]
    rows[:, 1:][present] = local[parents[present]]
    joint_pairs = joint_offsets = joint_targets = None
    if sibling_parent_roles is not None and sibling_transmission_model == 'joint':
        eligible = np.flatnonzero(sibling_parent_roles >= 0)
        eligible_groups, first = np.unique(groups[eligible], return_index=True)
        typed_parents = parents[eligible[first]].max(axis=1)
        include = np.isin(member_groups, eligible_groups)
        group_indices = np.searchsorted(eligible_groups, member_groups[include])
        # All typed full siblings share this parent. Keep them grouped by
        # sibship, even when a sibling is absent from the phenotype/keep file.
        joint_pairs = np.column_stack((local[members[include]], local[typed_parents[group_indices]]))
        joint_offsets = np.r_[0, np.bincount(group_indices).cumsum()].astype(dtype)
        member_index = _remap_rows(joint_pairs[:, 0], len(observed))
        joint_targets = member_index[rows[eligible, 0]]
    return SamplePlan(cohort[:, 1], cohort[:, 0], observed, np.empty(0, dtype=dtype), rows,
                      np.where(present, 0, -1).astype(np.int8), local[members],
                      np.r_[0, n_members.cumsum()].astype(dtype), targets.astype(dtype),
                      np.r_[0, n_targets.cumsum()].astype(dtype), np.count_nonzero(design == TRIO),
                      False, False, False, True, len(observed_ids), design, sibling_parent_roles,
                      joint_pairs, joint_offsets, joint_targets)


def _sample_plan(ped, observed_ids, observed_index, imp_fams, ids, *, parsum=False, sib=False,
                 sib_diff=False, include_unrel=False, trios_sibs=False, verbose=False, select_only=False):
    if ped.ndim != 2 or ped.shape[1] < 4:
        raise ValueError('Pedigree must include family, individual, paternal and maternal IDs')
    ids = observed_ids if ids is None else np.asarray(ids)
    row_dtype = _index_dtype(max(len(observed_ids), 0 if imp_fams is None else len(imp_fams)))
    rows = np.full((len(ids), 3), -1, dtype=row_dtype)
    statuses = np.full((len(ids), 2), -1, dtype=np.int8)
    rows[:, 0] = observed_index.lookup(ids)
    pedigree_index = IdIndex(ped[:, 1])
    ped_rows = pedigree_index.lookup(ids)
    in_ped = np.flatnonzero(ped_rows >= 0)
    ped_rows = ped_rows[in_ped]
    families = np.full(len(ids), '', dtype=ped[:, 0].dtype)
    families[in_ped] = ped[ped_rows, 0]
    if not sib_diff:
        family_indices = None
        if imp_fams is not None:
            family_indices = IdIndex(imp_fams).lookup(families[in_ped])
        for parent in (0, 1):
            observed_parent = observed_index.lookup(ped[ped_rows, 2 + parent])
            present = observed_parent >= 0
            rows[in_ped[present], 1 + parent] = observed_parent[present]
            statuses[in_ped[present], parent] = 0
            if family_indices is not None:
                missing = (~present) & (family_indices >= 0)
                if ped.shape[1] >= 6:
                    missing &= ped[ped_rows, 4 + parent] == 'False'
                elif np.any(missing):
                    raise ValueError('Imputed genotypes require pedigree columns has_father and has_mother')
                rows[in_ped[missing], 1 + parent] = family_indices[missing]
                statuses[in_ped[missing], parent] = 1

    if sib or sib_diff or trios_sibs:
        family_groups, n_families = _siblings(ped, observed_ids, pedigree_index)
        with_sibling = np.zeros(len(ids), dtype=bool)
        called = rows[:, 0] >= 0
        with_sibling[called] = family_groups[rows[called, 0]] >= 0
    if sib_diff:
        cohort = np.flatnonzero(with_sibling)
        trio_count = 0
    elif trios_sibs:
        trios = np.flatnonzero((rows >= 0).all(axis=1))
        siblings = np.flatnonzero(with_sibling & (statuses < 0).any(axis=1))
        trio_count = len(trios)
        cohort = np.concatenate((trios, siblings))
        if verbose:
            print(f'{trio_count} individuals have complete parental genotypes.')
            print(f'{len(siblings)} individuals have no complete parental genotypes, but have sib genotypes.')
    else:
        complete = (rows >= 0).all(axis=1)
        if sib:
            complete &= with_sibling
        if not np.any(complete):
            detail = ' The unified estimator cannot be performed due to collinearity.' if include_unrel else ''
            raise ValueError('No individuals with phenotype observations and complete observed/imputed '
                             f'genotype observations.{detail}')
        eligible = complete
        if include_unrel:
            # The linear unrelated estimator predicts both parental dosages.
            eligible = eligible | ((rows[:, 0] >= 0) & (statuses < 0).all(axis=1))
        if sib:
            eligible &= with_sibling
        cohort = np.flatnonzero(eligible)
        trio_count = 0
        if not parsum:
            n_observed_parents = np.count_nonzero((statuses[cohort] == 0).any(axis=1))
            if not n_observed_parents:
                if verbose:
                    print('No individuals with observed parental genotypes. Using the sum of parental genotypes.')
                parsum = True
            elif n_observed_parents < 100 and verbose:
                print('Warning: few individuals have observed parental genotypes. Consider --parsum.')
    if not len(cohort):
        raise NoEligibleFamilySamples('No individuals with phenotype observations and genotype observations for this family design')

    if select_only:
        return ids[cohort], families[cohort], statuses[cohort], trio_count

    ids, families, rows, statuses = ids[cohort], families[cohort], rows[cohort], statuses[cohort]
    observed_needed = np.zeros(len(observed_ids), dtype=bool)
    observed_needed[rows[:, 0]] = True
    observed_needed[rows[:, 1:][statuses == 0]] = True
    empty = np.empty(0, dtype=row_dtype)
    sib_members, member_offsets, sib_targets, target_offsets = empty, empty, empty, empty
    if sib or sib_diff or (trios_sibs and trio_count < len(ids)):
        target_start = trio_count if trios_sibs else 0
        target_groups = family_groups[rows[target_start:, 0]]
        selected_groups = np.zeros(n_families + 1, dtype=bool)
        selected_groups[target_groups] = True
        members = np.flatnonzero(selected_groups[family_groups])
        observed_needed[members] = True
        order = np.argsort(family_groups[members], kind='stable')
        sib_members = members[order]
        member_sizes = np.bincount(family_groups[sib_members], minlength=n_families)[selected_groups[:-1]]
        member_offsets = np.insert(member_sizes.cumsum(), 0, 0).astype(row_dtype, copy=False)
        sib_targets = (target_start + np.argsort(target_groups, kind='stable')).astype(row_dtype, copy=False)
        target_sizes = np.bincount(target_groups, minlength=n_families)[selected_groups[:-1]]
        target_offsets = np.insert(target_sizes.cumsum(), 0, 0).astype(row_dtype, copy=False)

    observed = np.flatnonzero(observed_needed).astype(row_dtype, copy=False)
    obs_index = _remap_rows(observed, len(observed_needed))
    rows[:, 0] = obs_index[rows[:, 0]]
    sib_members = obs_index[sib_members]
    observed_parent = statuses == 0
    rows[:, 1:][observed_parent] = obs_index[rows[:, 1:][observed_parent]]
    imputed_parent = statuses == 1
    imputed = empty
    if np.any(imputed_parent):
        imputed_needed = np.zeros(len(imp_fams), dtype=bool)
        imputed_needed[rows[:, 1:][imputed_parent]] = True
        imputed = np.flatnonzero(imputed_needed).astype(row_dtype, copy=False)
        imp_index = _remap_rows(imputed, len(imp_fams))
        rows[:, 1:][imputed_parent] = imp_index[rows[:, 1:][imputed_parent]]
    plan = SamplePlan(ids, families, observed, imputed, rows, statuses, sib_members, member_offsets,
                      sib_targets, target_offsets, trio_count, parsum, sib, sib_diff, trios_sibs,
                      len(observed_ids))
    for value in plan:
        if isinstance(value, np.ndarray):
            value.setflags(write=False)
    return plan


@njit(inline='always')
def _observed_dosage(observed, row, variant):
    value = observed[row, variant]
    return np.float32(np.nan) if value == -127 else np.float32(value)


@njit(inline='always')
def _parent_dosage(observed, imputed, index, status, variant, flipped):
    if status == 0:
        return _observed_dosage(observed, index, variant)
    if status == 1:
        value = imputed[index, variant]
        return np.float32(2) - value if flipped else value
    return np.float32(-1)


@njit(inline='always')
def _family_row(out, row, observed, imputed, rows, status, flipped, parsum, sib, sib_diff, robust, counts, num_al):
    for j in range(out.shape[2]):
        out[row, 0, j] = _observed_dosage(observed, rows[row, 0], j)
    if sib_diff:
        return
    first_parent = 2 if sib else 1
    dad_status, mom_status = status[row, 0], status[row, 1]
    dad_index, mom_index = rows[row, 1], rows[row, 2]
    for j in range(out.shape[2]):
        dad = _parent_dosage(observed, imputed, dad_index, dad_status, j, flipped[j])
        mom = _parent_dosage(observed, imputed, mom_index, mom_status, j, flipped[j])
        if parsum:
            out[row, first_parent, j] = dad + mom if mom_status >= 0 else dad
        else:
            out[row, first_parent, j] = dad
            out[row, first_parent + 1, j] = mom
        if robust:
            count = np.float32(4) if dad_status == 0 and mom_status == 0 else np.float32(2)
            if dad_status == 1:
                count = num_al[dad_index, j]
            if mom_status == 1:
                count = num_al[mom_index, j]
            counts[row, j] = count


@njit(inline='always')
def _sibship(out, observed, members, member_offsets, targets, target_offsets, sib, trios_sibs, group,
             available_sibs, parent_status):
    start, stop = member_offsets[group], member_offsets[group + 1]
    target_start, target_stop = target_offsets[group], target_offsets[group + 1]
    count = stop - start - int(sib)
    for j in range(out.shape[2]):
        total = np.float32(0)
        called = 0
        for i in range(start, stop):
            value = _observed_dosage(observed, members[i], j)
            if available_sibs and np.isnan(value):
                continue
            total += value
            called += 1
        for index in range(target_start, target_stop):
            row = targets[index]
            mean = (total - out[row, 0, j]) / count if sib else total / count
            if available_sibs:
                mean = total / called if called >= 2 else np.float32(np.nan)
                # Observed robust layout for siblings: offspring dosage,
                # sibship mean, optional typed-parent dosage (either role).
                if parent_status[row, 0] == 0:
                    out[row, 2, j] = out[row, 1, j]
                elif parent_status[row, 1] < 0:
                    out[row, 2, j] = np.float32(np.nan)
            out[row, 1, j] = mean
            if trios_sibs and not available_sibs:
                out[row, 2, j] = mean


@njit(cache=True, nogil=True)
def _assemble(out, observed, imputed, rows, status, members, member_offsets, targets, target_offsets,
              parsum, sib, sib_diff, trios_sibs, flipped, robust, counts, num_al, available_sibs=False):
    for row in range(out.shape[0]):
        _family_row(out, row, observed, imputed, rows, status, flipped, parsum, sib, sib_diff,
                    robust, counts, num_al)
    for group in range(len(member_offsets) - 1):
        _sibship(out, observed, members, member_offsets, targets, target_offsets, sib, trios_sibs,
                 group, available_sibs, status)


@njit(cache=True, nogil=True, parallel=True)
def _assemble_parallel(out, observed, imputed, rows, status, members, member_offsets, targets, target_offsets,
                       parsum, sib, sib_diff, trios_sibs, flipped, robust, counts, num_al, available_sibs=False):
    for row in prange(out.shape[0]):
        _family_row(out, row, observed, imputed, rows, status, flipped, parsum, sib, sib_diff,
                    robust, counts, num_al)
    for group in prange(max(0, len(member_offsets) - 1)):
        _sibship(out, observed, members, member_offsets, targets, target_offsets, sib, trios_sibs,
                 group, available_sibs, status)


def _chunk_spans(indices, chunk_width, limit):
    """Group sorted indices by adjacent occupied chunks, within a transfer limit."""
    # Align tile boundaries to the stored chunks unless one chunk exceeds the limit.
    width = (limit // chunk_width) * chunk_width or limit
    chunk_ids = indices // chunk_width
    split = (np.diff(chunk_ids) > 1) | (indices[1:] // width != indices[:-1] // width)
    boundaries = np.r_[0, np.flatnonzero(split) + 1, len(indices)]
    spans = []
    for start, end in zip(boundaries[:-1], boundaries[1:]):
        selected = indices[start:end]
        source = slice(int(selected[0]), int(selected[-1]) + 1)
        offsets = None if source.stop - source.start == len(selected) else selected - source.start
        spans.append((slice(start, end), source, offsets))
    return spans


def imputed_matrix_shape(dataset):
    """Family and marker counts for a dense or allele-encoded imputation matrix."""
    return tuple(map(int, dataset.attrs['shape'])) if isinstance(dataset, h5py.Group) else dataset.shape


def _axis_indices(selection, size):
    if selection is None:
        return np.arange(size)
    if isinstance(selection, slice):
        return np.arange(*selection.indices(size))
    indices = np.asarray(selection)
    if indices.ndim != 1:
        raise IndexError('Expected a one-dimensional family or variant selection')
    if indices.dtype.kind == 'b':
        if len(indices) != size:
            raise IndexError('Boolean selection must have the same length as the matrix axis')
        return np.flatnonzero(indices)
    if not indices.size:
        return np.empty(0, dtype=np.intp)
    if indices.dtype.kind not in 'iu':
        raise IndexError('Family and variant indices must be integers')
    lower = indices.min()
    if indices.max() >= size or (indices.dtype.kind == 'i' and lower < -size):
        raise IndexError('Family or variant index is out of bounds')
    if indices.dtype.kind == 'i' and lower < 0:
        indices = np.where(indices < 0, indices.astype(np.intp) + size, indices)
    return indices


def read_imputed_matrix(dataset, rows=None, variants=None, *, dtype=None):
    """Read an imputed matrix in the requested family and variant order.

    Pass the open HDF5 dosage or allele-count field. Each axis accepts a slice,
    an integer index vector (including repeats), or a boolean mask. Omitting an
    axis selects all its entries. The result retains the stored dosage precision
    unless an output dtype is specified.
    """
    n_families, n_variants = imputed_matrix_shape(dataset)
    return _read_imputed(dataset, _axis_indices(rows, n_families), _axis_indices(variants, n_variants), dtype)


def _read_imputed(dataset, rows, variants, dtype=np.float32):
    """Gather selected HDF5 chunks for the family × SNP matrix in C order."""
    if isinstance(dataset, h5py.Group):
        from snipar.imputation.allele_storage import read_allele_matrix

        return read_allele_matrix(dataset, rows, variants, dtype=dtype)

    rows, variants = np.asarray(rows), np.asarray(variants)
    shape = (len(rows), len(variants))
    if not np.all(rows[1:] > rows[:-1]) or not np.all(variants[1:] > variants[:-1]):
        unique_rows, row_order = np.unique(rows, return_inverse=True)
        unique_cols, col_order = np.unique(variants, return_inverse=True)
        return _read_imputed(dataset, unique_rows, unique_cols, dtype)[np.ix_(row_order, col_order)]

    dtype = dataset.dtype if dtype is None else np.dtype(dtype)
    result = np.empty(shape, dtype)
    if not shape[0] or not shape[1]:
        return result
    row_slice = slice(int(rows[0]), int(rows[-1]) + 1)
    col_slice = slice(int(variants[0]), int(variants[-1]) + 1)
    row_span, col_span = row_slice.stop - row_slice.start, col_slice.stop - col_slice.start
    if shape == (row_span, col_span):
        dataset.read_direct(result, source_sel=(row_slice, col_slice))
        return result
    if dataset.chunks is None:
        # With no decompression step, short HDF5 point lists avoid reading
        # intervening values and can transfer directly into the output.
        if shape[0] == row_span and shape[1] <= 512:
            dataset.read_direct(result, source_sel=(row_slice, variants))
            return result
        if shape[1] == col_span and shape[0] <= 64:
            dataset.read_direct(result, source_sel=(rows, col_slice))
            return result

    # Fancy HDF5 selections can cost more to construct than the I/O itself.
    # Decompress adjacent occupied chunks into one rectangle and gather in
    # NumPy. For legacy contiguous files, coalesce short gaps to limit seeks.
    chunk_rows, chunk_cols = dataset.chunks or (32, 128)
    max_cells = (2 << 20) // dtype.itemsize
    columns = _chunk_spans(variants, chunk_cols, max(1, max_cells // min(row_span, chunk_rows)))
    widest = max(source.stop - source.start for _, source, _ in columns)
    families = _chunk_spans(rows, chunk_rows, max_cells // widest)
    # All binary16 values are exactly representable in float32. Converting
    # during the final gather avoids expanding unused values in each tile.
    native = dataset.dtype == dtype or (dataset.dtype == np.float16 and dtype == np.float32)
    reader = dataset if native else dataset.astype(dtype)
    for dest_rows, source_rows, row_offsets in families:
        for dest_cols, source_cols, col_offsets in columns:
            source = (source_rows, source_cols)
            target = (dest_rows, dest_cols)
            if row_offsets is None and col_offsets is None:
                dataset.read_direct(result, source_sel=source, dest_sel=target)
            else:
                tile = reader[source]
                if row_offsets is None:
                    result[target] = tile[:, col_offsets]
                elif col_offsets is None:
                    result[target] = tile[row_offsets]
                else:
                    result[target] = tile[np.ix_(row_offsets, col_offsets)]
    return result
