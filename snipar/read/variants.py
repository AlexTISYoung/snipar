"""Alignment of observed variants to the columns in an imputation file."""
from typing import NamedTuple

import numpy as np

from snipar.imputation.variant_index import INDEX, PAGES, read_variant_index


class NoMatchingVariantsError(ValueError):
    """No compatible SNPs remain after aligning observed and imputed genotypes."""


class MatchedVariants(NamedTuple):
    chromosome: np.ndarray
    sid: np.ndarray
    pos: np.ndarray
    alleles: np.ndarray
    flipped: np.ndarray
    imputed: np.ndarray
    observed: np.ndarray

    def subset(self, indices):
        return MatchedVariants(*(column[indices] for column in self))

    def with_imputed_mask(self, size):
        # Preserve the return format of the BED and BGEN matching functions.
        mask = np.zeros(size, dtype=bool)
        mask[self.imputed] = True
        return (*self[:5], mask, self.observed)


def bgen_variant_ids(reader):
    """Choose the SNPIDs used in output, falling back to rsIDs for placeholder SNPIDs."""
    if hasattr(reader, 'analysis_variant_ids'):
        return reader.analysis_variant_ids
    sid = np.asarray(reader.ids)
    rsid = np.asarray(reader.rsids)
    if sid.size and np.all(sid == sid[0]) and (sid.size > 1 or sid[0] in ('', '.')):
        return rsid, None
    return sid, rsid


def _unique_ids(ids):
    if ids.size < 2 or np.all(ids[1:] > ids[:-1]):
        keep = (ids != '') & (ids != '.')
        return ids[keep], np.flatnonzero(keep)
    values, indices, counts = np.unique(ids, return_index=True, return_counts=True)
    keep = (counts == 1) & (values != '') & (values != '.')
    return values[keep], indices[keep]


def _intersect_sorted(a, b):
    """Match sorted unique IDs without sorting a concatenated string array."""
    if len(a) > len(b):
        right, left = _intersect_sorted(b, a)
        return left, right
    pos = np.searchsorted(b, a)
    possible = np.flatnonzero(pos < len(b))
    left = possible[b[pos[possible]] == a[possible]]
    return left, pos[left]


def _requested_observed(sid, snp_ids):
    if snp_ids is None:
        return _unique_ids(sid)
    requested, _ = _unique_ids(np.asarray(snp_ids, dtype=str))
    if not len(requested):
        return requested, np.empty(0, dtype=np.intp)
    # Search a small sorted panel for each observed ID, keeping all its original
    # occurrences so duplicate observed IDs are still excluded on a subset.
    if len(requested) * 4 < len(sid):
        matches = np.searchsorted(requested, sid).clip(max=len(requested) - 1)
        rows = np.flatnonzero(requested[matches] == sid)
        keys, keep = _unique_ids(sid[rows])
        return keys, rows[keep]
    keys, rows = _unique_ids(sid)
    keep, _ = _intersect_sorted(keys, requested)
    return keys[keep], rows[keep]


def _match_ids(sid, imp_sid, aliases, observed, indexed_columns=None):
    observed_ids, observed_idx = observed
    if indexed_columns is None:
        imputed_ids, imputed_idx = _unique_ids(imp_sid)
    elif np.any(indexed_columns < 0):
        valid = indexed_columns >= 0
        imputed_ids, imputed_idx = imp_sid[valid], indexed_columns[valid]
    else:
        imputed_ids, imputed_idx = imp_sid, indexed_columns
    obs, imp = _intersect_sorted(observed_ids, imputed_ids)
    obs, imp = observed_idx[obs], imputed_idx[imp]
    if aliases is not None and obs.size < min(observed_idx.size, imputed_idx.size):
        # Phased BGEN imputation stores rsIDs. Only use an alias when neither
        # record has a competing primary ID match, including a duplicate ID.
        alias_ids, alias_idx = _unique_ids(aliases)
        ai, ii = _intersect_sorted(alias_ids, imputed_ids)
        shared = alias_ids[ai]
        rows = alias_idx[ai]
        unique_observed = np.zeros(len(sid), dtype=bool)
        unique_observed[observed_idx] = True
        keep = unique_observed[rows] & ~np.isin(shared, sid) & ~np.isin(sid[rows], imp_sid)
        obs = np.concatenate((obs, rows[keep]))
        imp = np.concatenate((imp, imputed_idx[ii[keep]]))
    return obs, imp


def _bim_column(bim, column, rows):
    """Read allele/chromosome strings for increasing imputation column indices."""
    span = rows[-1] - rows[0] + 1
    if span == len(rows):
        return bim.asstr(encoding='utf-8')[rows[0]:rows[-1] + 1, column]
    # Bound the amount of unrequested metadata decoded for a scattered panel.
    # Read a single interval per group (also works with contiguous legacy BIM).
    row_bytes = max(1, bim.shape[1] * bim.dtype.itemsize)
    page = max(1, (256 * 1024) // row_bytes)
    groups = np.split(rows, np.flatnonzero(np.diff(rows // page)) + 1)
    parts = []
    for group in groups:
        block = bim[group[0]:group[-1] + 1, column]
        parts.append(block[group - group[0]])
    return np.asarray([s.decode('utf-8') for s in np.concatenate(parts)], dtype=object)


def match_variants(sid, chromosome, pos, alleles, imputation, snp_ids=None, start=0, end=None, aliases=None):
    """Match unique IDs and allele pairs, in increasing HDF5 column order."""
    columns = list(imputation['bim_columns'].asstr(encoding='utf-8')[:])
    bim = imputation['bim_values']
    if snp_ids is None and (start != 0 or end is not None):
        snp_ids = sid[start:end]
    observed = None
    aligned = False
    indexed_columns = None
    if INDEX in imputation and PAGES in imputation and imputation[INDEX].attrs.get('marker_count') == len(bim):
        queries = None
        if snp_ids is not None or len(sid) * 4 < len(bim):
            observed = _requested_observed(sid, snp_ids)
            queries = observed[0]
            if aliases is not None:
                queries = np.concatenate((queries, aliases[observed[1]]))
        records = read_variant_index(imputation, queries)
        try:
            imp_sid = records['id'].astype(str)
        except UnicodeDecodeError:
            imp_sid = np.strings.decode(records['id'], 'utf-8')
        indexed_columns = records['column']
        # A complete one-to-one index also certifies uniqueness. Most GWAS
        # inputs are the same chromosome in the original marker order.
        aligned = (snp_ids is None and len(records) == len(sid) == len(bim)
                   and np.all(indexed_columns >= 0) and np.array_equal(sid[indexed_columns], imp_sid))
    else:
        strings = bim.asstr(encoding='utf-8')
        if 'rsid' in columns:
            imp_sid = strings[:, columns.index('rsid')]
        if 'rsid' not in columns or not np.any((imp_sid != '') & (imp_sid != '.')):
            if 'id' not in columns:
                raise ValueError('Cannot find imputed SNP ids')
            imp_sid = strings[:, columns.index('id')]
        imp_sid = imp_sid.astype(str)
    if aligned:
        obs = imp = np.arange(len(sid))
    else:
        if observed is None:
            observed = _requested_observed(sid, snp_ids)
        obs, imp = _match_ids(sid, imp_sid, aliases, observed, indexed_columns)
        if obs.size == 0:
            raise NoMatchingVariantsError('No SNPs with unique IDs in common between imputed and observed data')
        order = np.argsort(imp)
        obs, imp = obs[order], imp[order]

    if 'allele_ids' in columns:
        imputed_pairs = _bim_column(bim, columns.index('allele_ids'), imp)
        a, b = alleles[obs].T
        forward = imputed_pairs == np.strings.add(np.strings.add(a, ','), b)
        reverse = imputed_pairs == np.strings.add(np.strings.add(b, ','), a)
    elif 'allele1' in columns and 'allele2' in columns:
        a1 = _bim_column(bim, columns.index('allele1'), imp)
        a2 = _bim_column(bim, columns.index('allele2'), imp)
        forward = (a1 == alleles[obs, 0]) & (a2 == alleles[obs, 1])
        reverse = (a1 == alleles[obs, 1]) & (a2 == alleles[obs, 0])
    else:
        raise ValueError('Cannot find imputed allele identifiers')

    keep = forward | reverse
    if not np.any(keep):
        raise NoMatchingVariantsError('No alleles match between observed and imputed genotypes')
    if not np.all(keep):
        print(f'Removing {np.sum(~keep)} SNPs with mismatched alleles between imputed and observed')
    obs, imp = obs[keep], imp[keep]
    chrom = chromosome[obs]
    if 'Chr' in columns and np.any(chrom == ''):
        missing = chrom == ''
        chrom = chrom.astype(object)
        chrom[missing] = _bim_column(bim, columns.index('Chr'), imp[missing])
    return MatchedVariants(chrom, sid[obs], pos[obs], alleles[obs], (reverse & ~forward)[keep], imp, obs)


def observed_variant_indices(observed_ids, requested, preserve_order):
    """Match only unambiguous IDs, optionally retaining the caller's requested order."""
    unique, indices = _unique_ids(observed_ids)
    if requested is None:
        return np.sort(indices) if preserve_order else indices
    requested = np.asarray(requested)
    if not preserve_order:
        requested, _ = _unique_ids(requested)
    locations = np.searchsorted(unique, requested)
    valid = locations < len(unique)
    locations = locations[valid]
    return indices[locations[unique[locations] == requested[valid]]]


def sibling_sample_indices(sibpairs, id_dict, format_name):
    """Use each observed sibling once even if the pedigree contains several pairs."""
    pairs = np.asarray(sibpairs, dtype=str).reshape(-1, 2) if sibpairs is not None else []
    present = [(first, second) for first, second in pairs if first in id_dict and second in id_dict]
    dropped = len(pairs) - len(present)
    if dropped:
        print(f'{dropped} sibling pairs do not both have genotypes in {format_name}')
    if not present:
        raise ValueError(f'No sibling pairs have both genotypes in {format_name}')
    return np.array(sorted({id_dict[iid] for pair in present for iid in pair}), dtype=int)
