from snipar.gtarray import gtarray
import numpy as np
from snipar.read import prepare_gts_matrix
from snipar.read.variants import NoMatchingVariantsError
from snipar.resources import plan_batches
from snipar.utilities import *
from scipy.optimize import fmin_l_bfgs_b
from numba import njit, prange
import numpy.ma as ma
import snipar.slmm as slmm
import numdifftools as nd
import warnings
from contextlib import nullcontext
import gzip
from os import fsdecode, PathLike
from pathlib import Path
from snipar.read.family import IdIndex
from snipar.pgs_am import *


@njit(cache=True, nogil=True, parallel=True)
def _add_score_block(dosages, mask, indices, weights, scales, sums, called):
    """Center and score one tile using numeric buffers only."""
    means = np.empty(indices.size)
    n_rows, n_cols, _ = dosages.shape
    for v in prange(indices.size):
        variant = indices[v]
        total = 0.
        count = 0
        for row in range(n_rows):
            value = dosages[row, 0, variant]
            if np.isfinite(value) and (mask is None or not mask[row, 0, variant]):
                total += value
                count += 1
        means[v] = total / count if count else np.nan
    # With Fortran-order genotype input each tile traverses contiguous sample
    # ranges. Threads update disjoint output rows and reductions are ordered.
    tile = 1024
    for block in prange((n_rows + tile - 1) // tile):
        first = block * tile
        last = min(first + tile, n_rows)
        for col in range(n_cols):
            for v in range(indices.size):
                if not np.isfinite(means[v]):
                    continue
                center = means[v] * scales[col]
                variant, weight = indices[v], weights[v]
                for row in range(first, last):
                    value = dosages[row, col, variant]
                    if np.isfinite(value) and (mask is None or not mask[row, col, variant]):
                        sums[row, col] += (value - center) * weight
                        called[row, col] = True


def _score_batch(genotypes, indices, weights, cols, sums, called):
    data = genotypes.gts
    if genotypes.ndim == 2:
        data = data[:, None, :]
    mask = ma.getmask(data)
    if np.ndim(mask) == 0:
        if mask:
            return
        mask = None
    scales = np.where(np.asarray(cols) == 'parental', 2, 1)
    _add_score_block(data.data, mask, indices, weights, scales, sums, called)


class pgs(object):
    """Define a polygenic score based on a set of SNPs with weights and ref/alt allele pairs.

    Args:
        snp_ids : :class:`~numpy:numpy.array`
            [L] vector of SNP ids
        weights : :class:`~numpy:numpy.array`
            [L] vector of weights of equal length to snp_ids
        alleles : :class:`~numpy:numpy.array`
            [L x 2] matrix of ref and alt alleles for the SNPs. L must match size of snp_ids

    Returns:
        pgs : :class:`snipar.pgs`

    """
    def __init__(self,snp_ids,weights,alleles, *, a1_freq=None, _snp_dict=None):
        snp_ids = np.asarray(snp_ids)
        weights = np.asarray(weights)
        alleles = np.asarray(alleles)
        if snp_ids.ndim != 1 or weights.shape != snp_ids.shape or alleles.shape != (snp_ids.size, 2):
            raise ValueError('PGS SNP IDs, weights and allele pairs have incompatible shapes')
        if not np.isfinite(weights).all():
            raise ValueError('PGS weights must be finite')
        self.snp_ids = snp_ids
        self.snp_dict = make_id_dict(snp_ids) if _snp_dict is None else _snp_dict
        if len(self.snp_dict) != len(snp_ids):
            raise ValueError('PGS weights must have unique SNP IDs')
        self.weights = weights
        self.a1_freq = None if a1_freq is None else np.asarray(a1_freq, float)
        if self.a1_freq is not None and self.a1_freq.shape != weights.shape:
            raise ValueError("A1_FREQ must have one frequency per weight")
        self.alleles = alleles
    
    def remove_zeros(self):
        zero_weight = self.weights==0
        n_zero = np.sum(zero_weight)
        if n_zero>0:
            print('Filtering '+str(n_zero)+' SNPs with zero weight')
            self.snp_ids = self.snp_ids[~zero_weight]
            self.snp_dict = make_id_dict(self.snp_ids)
            self.weights = self.weights[~zero_weight]
            if self.a1_freq is not None:
                self.a1_freq = self.a1_freq[~zero_weight]
            self.alleles = self.alleles[~zero_weight]
        else:
            print('No zero weight SNPs found')

    def _align_markers(self, ids, alleles):
        """Return genotype rows, weight rows and allele orientation for this panel."""
        weight_indices = np.fromiter((self.snp_dict.get(snp, -1) for snp in ids),
                                     dtype=np.intp, count=len(ids))
        variants = np.flatnonzero(weight_indices >= 0)
        weight_indices = weight_indices[variants]
        score_alleles = self.alleles[weight_indices]
        genotype_alleles = alleles[variants]
        forward = np.all(score_alleles == genotype_alleles, axis=1)
        reverse = np.all(score_alleles == genotype_alleles[:, ::-1], axis=1) & ~forward
        matched = forward | reverse
        if not np.all(matched):
            print(f'Removing {np.sum(~matched)} SNPs due to allele mismatch between genotypes and PGS alleles')
        return variants[matched], weight_indices[matched], np.where(reverse[matched], -1, 1)

    def _align_weights(self, ids, alleles):
        variants, index, sign = self._align_markers(ids, alleles)
        return variants, self.weights[index] * sign

    def compute(self, garray, cols=None):
        """Calculate centered polygenic scores for each genotype column."""
        if not isinstance(garray, gtarray):
            raise ValueError('Must be of gtarray class')
        if garray.alleles is None:
            raise ValueError('Alleles of genotype matrix must be provided')
        indices, weights = self._align_weights(garray.sid, garray.alleles)
        if not indices.size:
            print('No overlap between PGS SNPs and genotype SNPs')
            return None
        n_cols = 1 if garray.ndim == 2 else garray.shape[1]
        if cols is None:
            cols = ['proband'] + [f'relative_{i}' for i in range(1, n_cols)]
        cols = np.asarray(cols)
        if cols.shape != (n_cols,):
            raise ValueError('Provide one PGS column name per genotype column')
        sums = np.zeros((garray.shape[0], n_cols), order='F')
        called = np.zeros(sums.shape, dtype=bool, order='F')
        _score_batch(garray, indices, weights, cols, sums, called)
        sums[~called] = np.nan
        dtype = garray.dtype if garray.ndim == 3 and garray.dtype.kind == 'f' else np.float64
        return pgarray(sums.astype(dtype, copy=False), garray.ids, sid=cols, fams=garray.fams,
                       par_status=garray.par_status, ped=garray.ped)


def read_weights(weights, SNP='SNP', beta_col='b', A1='A1', A2='A2', sep=None, *, read_frequency=False):
    """Read one allele-weight column, retaining the original scalar API."""
    return read_weight_columns(weights, [beta_col], SNP, A1, A2, sep, read_frequency=read_frequency)[0]


def read_weight_columns(weights, beta_cols, SNP='SNP', A1='A1', A2='A2', sep=None, *, read_frequency=False):
    """Read a panel once and share the marker identifiers, alleles and index across scores."""
    if not beta_cols:
        raise ValueError('Specify at least one weight column')
    columns = [SNP, A1, A2, *beta_cols]
    is_path = isinstance(weights, (str, bytes, PathLike))
    if is_path:
        weights = fsdecode(weights)
        # Inspect the header before pandas disambiguates duplicate names. Only
        # materialize the required fields, even for wide summary-statistic files.
        from snipar.sumstats import read_columns, read_text_header
        header = read_text_header(weights, sep, comments="#")
    else:
        table = np.loadtxt(weights, dtype=str, delimiter=sep, ndmin=2)
        header = table[0].tolist() if table.size else []
    use_freq = read_frequency and 'A1_FREQ' in header
    if use_freq:
        columns.append('A1_FREQ')
    if len(set(columns)) != len(columns) or any(header.count(name) != 1 for name in columns):
        raise ValueError('Weight file must contain each required column exactly once: ' + ', '.join(columns))
    if is_path:
        dtype = dict.fromkeys(beta_cols, float)
        dtype.update({SNP: str, A1: str, A2: str})
        frame = read_columns(weights, columns, delimiter=sep, dtype=dtype,
                             comment='#', keep_default_na=False, float_precision='round_trip')
        ids = frame[SNP].to_numpy(dtype=str)
        alleles = frame[[A1, A2]].to_numpy(dtype=str)
        effects = [frame[name].to_numpy() for name in beta_cols]
        freq = frame['A1_FREQ'].to_numpy(dtype=float) if use_freq else None
    else:
        ids = table[1:, header.index(SNP)]
        alleles = table[1:, [header.index(A1), header.index(A2)]]
        effects = [table[1:, header.index(name)].astype(float) for name in beta_cols]
        freq = table[1:, header.index('A1_FREQ')].astype(float) if use_freq else None
    if not len(ids):
        raise ValueError('Weights file must contain a header and at least one variant')
    print(f'Read weights for {len(ids)} variants')
    # remove_zeros replaces the arrays and index for an axis with a smaller panel.
    index = make_id_dict(ids)
    return [pgs(ids, b, alleles, a1_freq=freq, _snp_dict=index) for b in effects]


def _plink_pca_table(path, columns, sep, *, numeric=(), chunksize=None):
    """Read only the requested PLINK 2 fields. The first name may start with #."""
    from snipar.sumstats import read_columns, read_text_header
    names = read_text_header(path, sep)
    if names:
        names[0] = names[0].removeprefix('#')
    if len(set(names)) != len(names) or not set(columns).issubset(names):
        raise ValueError(f'{path} needs unique PLINK 2 columns including ' + ', '.join(columns))
    dtype = dict.fromkeys(columns, str)
    dtype.update(dict.fromkeys(numeric, float))
    return read_columns(path, columns, dtype=dtype, delimiter=sep, header=0, names=names,
                        keep_default_na=False, float_precision='round_trip', chunksize=chunksize)


def _plink_pca_frequencies(path, markers, sep):
    """Match by ID and both alleles, even for a larger, reordered reference panel."""
    freq = np.full(len(markers), np.nan)
    columns = ['ID', 'REF', 'ALT', 'ALT_FREQS']
    with _plink_pca_table(path, columns, sep, chunksize=100_000) as chunks:
        for frame in chunks:
            positions = markers.index.get_indexer(frame['ID'])
            rows = frame.loc[positions >= 0]
            positions = positions[positions >= 0]
            if rows.empty:
                continue
            if rows['ID'].duplicated().any() or np.isfinite(freq[positions]).any():
                raise ValueError('Duplicate SNP ID in --plink-freq for a selected marker')
            pair = rows[['REF', 'ALT']].to_numpy()
            if not np.array_equal(pair, markers.iloc[positions][['REF', 'ALT']].to_numpy()):
                raise ValueError('REF and ALT must match between --weights and --plink-freq')
            try:
                p = rows['ALT_FREQS'].to_numpy(dtype=float)
            except ValueError as error:
                raise ValueError('Expected a numeric ALT_FREQS per selected SNP in --plink-freq') from error
            if not ((p > 0) & (p < 1)).all():
                raise ValueError('Selected ALT_FREQS in --plink-freq must be strictly between 0 and 1')
            freq[positions] = p
    missing = np.flatnonzero(np.isnan(freq))
    if missing.size:
        raise ValueError(f'--plink-freq lacks {len(missing)} loading SNPs, including {markers.index[missing[0]]}')
    return freq


def read_plink_pca_weights(weights, frequencies, beta_cols, sep=None):
    """Convert PLINK 2 allele-wts loadings to coefficients on centered ALT dosages.

    For ALT dosage g and reference ALT frequency p, the standardized REF
    dosage is the negative of (g - 2p)/sqrt(2p(1-p)). Thus the coefficient
    uses the difference of the two allele loadings, once per SNP.
    """
    beta_cols = list(beta_cols)
    keys = ['ID', 'REF', 'ALT', 'A1']
    if not beta_cols or len(set(keys + beta_cols)) != len(keys) + len(beta_cols):
        raise ValueError('Specify distinct PC loading columns with --beta_col PC1 PC2 ...')
    rows = _plink_pca_table(weights, keys + beta_cols, sep, numeric=beta_cols)
    if (rows.empty or rows[keys].isin(['', '.']).any().any() or
            rows['ALT'].str.contains(',').any() or rows['REF'].str.contains(',').any() or
            (rows['REF'] == rows['ALT']).any()):
        raise ValueError('PLINK PCA requires nonmissing IDs and distinct biallelic REF and ALT')
    ref = rows['A1'] == rows['REF']
    alt = rows['A1'] == rows['ALT']
    if not (ref | alt).all():
        raise ValueError('PLINK PCA A1 must equal REF or ALT')
    a = rows.loc[alt].set_index('ID')
    r = rows.loc[ref].set_index('ID')
    del rows, ref, alt
    if not a.index.is_unique or not r.index.is_unique or len(a) != len(r):
        raise ValueError('Expected one REF and one ALT loading per unique SNP ID')
    r = r.reindex(a.index)
    markers = a[['REF', 'ALT']]
    if not markers.equals(r[['REF', 'ALT']]):
        raise ValueError('PLINK PCA loading rows must have matching ID, REF and ALT')
    effects = a[beta_cols].to_numpy(dtype=float) - r[beta_cols].to_numpy(dtype=float)
    if not np.isfinite(effects).all():
        raise ValueError('PLINK PCA loadings must be finite')
    del a, r
    freq = _plink_pca_frequencies(frequencies, markers, sep)
    effects /= np.sqrt(2 * freq * (1 - freq))[:, None]
    ids = markers.index.to_numpy(dtype=str)
    alleles = markers[['ALT', 'REF']].to_numpy(dtype=str)
    index = make_id_dict(ids)
    print(f'Read PLINK 2 allele loadings and reference frequencies for {len(ids)} variants')
    return [pgs(ids, b, alleles, a1_freq=freq, _snp_dict=index) for b in effects.T]


def read_pgs(pgs_file):
    table = np.loadtxt(pgs_file, dtype=str, comments=None, ndmin=2)
    if not table.size or not np.array_equal(table[0, :2], ['FID', 'IID']):
        raise ValueError('First two columns of PGS file must be FID and IID')
    has_parents = np.array_equal(table[0, 2:4], ['FATHER_ID', 'MOTHER_ID'])
    n_metadata = 4 if has_parents else 2
    # The common-marker fields accompany robust scores for GRDR only.
    # Ordinary --pgs replay must read the same scores as the original fit.
    if has_parents and 'shared_total' in table[0]:
        table = table[:, ~np.char.startswith(table[0], 'shared_')]
    header = table[0, n_metadata:]
    if not header.size or table.shape[0] < 2:
        raise ValueError('PGS file must contain at least one score column and one observation')
    if np.unique(header).size != header.size:
        raise ValueError('PGS column names must be unique')
    ids = table[1:, 1]
    if np.unique(ids).size != ids.size:
        raise ValueError('PGS individual IDs (IID) must be unique')
    ped = table[1:, :4].copy() if has_parents else None
    par_status = (ped[:, 2:4] == 'NA').astype(int) if has_parents else None
    values = table[1:, n_metadata:]
    values[np.isin(values, ['NA', 'N/A'])] = 'nan'
    return pgarray(values.astype(float), ids, sid=header, fams=table[1:, 0],
                   par_status=par_status, ped=ped)


def grandparent_score_ids(pedigree, ids):
    """Include parents whose own parental scores can supply grandparental scores."""
    ids = np.array(list(ids), dtype=str)
    selected = pedigree[np.isin(pedigree[:, 1], ids), 2:4]
    parents = selected.ravel()
    return np.union1d(ids, parents[(parents != '0') & (parents != '')])


def compute(pgs, bedfile=None, bgenfile=None, par_gts_f=None, ped=None, sib=False, compute_controls=False, verbose=True, batch_size=None, num_threads=None, *, ids=None):
    """Compute a polygenic score (PGS) for the individuals with observed genotypes and observed/imputed parental genotypes.

    Args:
        par_gts_f : :class:`str`
            path to HDF5 file with imputed parental genotypes
        gts_f : :class:`str`
            path to bed file with observed genotypes
        pgs : :class:`snipar.pgs`
            the PGS, defined by the weights for a set of SNPs and the alleles of those SNPs
        sib : :class:`bool`
            Compute the PGS for genotyped individuals with at least one genotyped sibling and observed/imputed parental genotypes. Default False.
        compute_controls : :class:`bool`
            Compute polygenic scores for control families (families with observed parental genotypes set to missing). Default False.
        ids : :class:`~numpy:numpy.array`
            Optional proband IDs. Observed relatives may contribute genotypes even when absent from this list.

    Returns:
        pg : :class:`snipar.gtarray`
            Return the polygenic score as a genotype array with columns: individual's PGS, mean of their siblings' PGS, observed/imputed paternal PGS,
            observed/imputed maternal PGS

    """
    if (bedfile is None) == (bgenfile is None):
        raise ValueError('Provide one BED or BGEN file')
    if compute_controls and par_gts_f is None:
        raise ValueError('Control PGSs require an imputed parental genotype file')
    if batch_size is not None and (int(batch_size) != batch_size or batch_size < 1):
        raise ValueError('PGS batch size must be a positive integer')

    with prepare_gts_matrix(ped=ped, bedfile=bedfile, bgenfile=bgenfile, par_gts_f=par_gts_f, ids=ids,
                            sib=sib, compute_controls=compute_controls, verbose=verbose,
                            num_threads=num_threads) as reader:
        try:
            matched = reader.match_variants(pgs.snp_ids, match_snp_ids=True)
        except NoMatchingVariantsError as exc:
            print(exc)
            return None
        indices, weights = pgs._align_weights(matched.sid, matched.alleles)
        if not indices.size:
            return None
        matched = matched.subset(indices)
        # Account for each group accumulator, call mask, output and HDF5/BGEN
        # scratch separately from the variant-dependent genotype buffers.
        score_bytes = sum(n * k * 16 for n, k in reader.group_shapes)
        _, width = plan_batches(len(weights), reader.bytes_per_variant, batch_size=batch_size,
                                fixed_bytes=score_bytes + reader.fixed_read_bytes)
        if verbose:
            print(f'Computing PGS in blocks of up to {width} variants')
        storage = []
        for start in range(0, len(weights), width):
            window = slice(start, start + width)
            block = reader.read(matched.subset(window), order='F')
            groups = block if compute_controls else (block,)
            for i, matrix in enumerate(groups):
                if i == len(storage):
                    names = ['proband', 'sibling'] if sib else ['proband']
                    names += ['paternal', 'maternal'] if matrix.shape[1] == len(names) + 2 else ['parental']
                    shape = matrix.shape[:2]
                    storage.append((np.zeros(shape, order='F'), np.zeros(shape, dtype=bool, order='F'),
                                    np.asarray(names), matrix.ids, matrix.fams, matrix.par_status, matrix.ped))
                sums, called, names, *_ = storage[i]
                local = weights[window]
                _score_batch(matrix, np.arange(local.size), local, names, sums, called)
            del matrix, groups, block
    scores = []
    for sums, called, names, ids, fams, status, pedigree in storage:
        sums[~called] = np.nan
        scores.append(pgarray(sums.astype(np.float32), ids, sid=names, fams=fams,
                              par_status=status, ped=pedigree))
    return scores if compute_controls else scores[0]


class pgarray(gtarray):

    def add(self, garray):
        """Sum scores across independent variant sets, matching by individual ID."""
        if not isinstance(garray, pgarray):
            raise ValueError('Must add to another pgarray')
        if self.gts.shape[1:] != garray.gts.shape[1:] or not np.array_equal(self.sid, garray.sid):
            raise ValueError('PGS arrays must have the same score columns')
        if np.array_equal(self.ids, garray.ids):
            left = right = slice(None)
        else:
            common = [iid for iid in self.id_dict if iid in garray.id_dict]
            if not common:
                raise ValueError('No IDs in common')
            left = [self.id_dict[iid] for iid in common]
            right = [garray.id_dict[iid] for iid in common]
        a, b = self.gts[left], garray.gts[right]
        combined = ma.array(a.filled(0) + b.filled(0), mask=ma.getmask(a) & ma.getmask(b))
        fams = None if self.fams is None else self.fams[left]
        par_status = None if self.par_status is None else self.par_status[left]
        ped = self.ped if self.ped is not None else garray.ped
        return pgarray(combined, self.ids[left], self.sid, alleles=self.alleles,
                       fams=fams, par_status=par_status, ped=ped)

    def filter_bpg(self):
        if self.par_status is None:
            raise(ValueError('Parental genotype status unknown so cannot restrict to both parents genotyped sample'))
        else:
            bpg_ids = self.ids[np.sum(self.par_status==0, axis=1)==2]
            self.filter_ids(bpg_ids)

    def estimate_r(self, return_se=True, parents_only=False):
        if self.fams is None or self.par_status is None:
            raise ValueError('Family IDs and parental genotype status are needed to estimate parental correlation')
        family_ids, inverse, sizes = np.unique(self.fams, return_inverse=True, return_counts=True)
        family_sizes = dict(zip(family_ids, sizes))
        if not len(family_ids):
            return np.nan, np.nan, family_sizes
        # Group once, keeping the first member in the original order.
        order = np.argsort(inverse, kind='stable')
        first = order[np.concatenate(([0], np.cumsum(sizes[:-1])))]
        scores = ma.asarray(self.gts, dtype=float).filled(np.nan)
        parents = np.full((len(family_ids), 2), np.nan)
        for i, name in enumerate(('paternal', 'maternal')):
            observed = self.par_status[first, i] == 0
            if name in self.sid_dict:
                parents[observed, i] = scores[first[observed], self.sid_dict[name]]
        has_both = np.isfinite(parents).all(axis=1)
        n_both = has_both.sum()
        r_par = np.nan
        if n_both >= 2 and np.all(parents[has_both].std(axis=0) > 0):
            r_par = np.clip(np.corrcoef(parents[has_both].T)[0, 1], -1, 1)
        if parents_only:
            se = (1 - r_par**2) / np.sqrt(n_both - 1) if n_both > 2 else np.nan
            return r_par, se, family_sizes

        proband = scores[:, self.sid_dict['proband']]
        usable = np.isfinite(proband)
        proband = _standardize(proband[usable])
        usable_indices = inverse[usable][np.isfinite(proband)]
        proband = proband[np.isfinite(proband)]
        n_sib = np.bincount(usable_indices, minlength=len(family_ids))
        sib_sum = np.bincount(usable_indices, weights=proband, minlength=len(family_ids))
        sib_sq = np.bincount(usable_indices, weights=proband**2, minlength=len(family_ids))
        for i in range(2):
            observed = np.isfinite(parents[:, i])
            parents[observed, i] = _standardize(parents[observed, i])
        n_par = np.isfinite(parents).sum(axis=1)
        par_sum = np.nansum(parents, axis=1)
        par_sq = np.nansum(parents**2, axis=1)
        informative = (n_sib + n_par) >= 2
        if not np.any(informative):
            return np.nan, np.nan, family_sizes

        sib_mean = sib_sum / np.sqrt(np.maximum(n_sib, 1))
        par_mean = par_sum / np.sqrt(np.maximum(n_par, 1))
        counts, group = np.unique(np.column_stack((n_sib[informative], n_par[informative])),
                                  axis=0, return_inverse=True)
        moments = np.column_stack([np.bincount(group, weights=values[informative]) for values in (
            sib_mean**2, par_mean**2, sib_mean * par_mean,
            np.maximum(sib_sq - sib_mean**2, 0), np.maximum(par_sq - par_mean**2, 0))])
        group_sizes = np.bincount(group)
        n_sib_pairs = ((n_sib * (n_sib - 1)) // 2).sum()
        r_sib = (np.sum(sib_sum**2 - sib_sq) / n_sib_pairs - 1) if n_sib_pairs else np.nan
        init_values = np.array([r_par, r_sib])
        init_weights = np.array([n_both, n_sib_pairs])
        finite = np.isfinite(init_values)
        r_init = np.average(init_values[finite], weights=init_weights[finite]) if np.any(finite) else 0.
        r_init = np.clip(r_init, -.999, .999)

        print('Finding MLE for correlation between parents scores')
        def objective(x):
            return _pgs_profile_loglik(x[0], counts, group_sizes, moments)

        fit, _, info = fmin_l_bfgs_b(objective, x0=[r_init], approx_grad=True,
                                    bounds=[(-.999, .999)])
        if info['warnflag'] == 0:
            r = fit[0]
            curvature = nd.Hessian(objective, step=min(1e-3, (1 - abs(r)) / 4))(fit).item()
            se = np.sqrt(2 / curvature) if curvature > 0 else np.nan
        else:
            print('Could not find MLE for correlation. Returning the observed family correlations.')
            r = r_init
            se = (1 - r**2) / np.sqrt(n_both + n_sib_pairs - 1) if n_both + n_sib_pairs > 1 else np.nan
        return r, se, family_sizes

    def am_adj(self):
        print('Estimating correlation between maternal and paternal PGSs assuming equilibrium')
        r, r_se, fsizes = self.estimate_r()
        print(f'Estimated correlation between maternal and paternal PGSs: {r:.4f} S.E.={r_se:.4f}')
        if np.isfinite(r_se) and r > 1.5 * r_se:
            family_sizes = np.array([fsizes[fam] for fam in self.fams])
            n_parents = (self.par_status == 0).sum(axis=1)
            no_parents = n_parents == 0
            print('Adjusting imputed PGSs for assortative mating')
            if 'parental' in self.sid_dict and 'paternal' not in self.sid_dict:
                self.gts[no_parents, self.sid_dict['parental']] *= npg_am_adj(r, family_sizes[no_parents])
            else:
                father, mother = (self.sid_dict[name] for name in ('paternal', 'maternal'))
                factor = npg_am_adj(r, family_sizes[no_parents])
                self.gts[no_parents, father] *= factor
                self.gts[no_parents, mother] *= factor
                for index, (imputed, observed) in enumerate(((father, mother), (mother, father))):
                    use = (n_parents == 1) & (self.par_status[:, index] == 1)
                    self.gts[use, imputed] = opg_am_adj(
                        self.gts[use, imputed], self.gts[use, observed], r, family_sizes[use])
        else:
            print('Signal to noise ratio for correlation estimate too small, so not performing assortative mating adjustment.')
        return r, r_se

    def scale(self, sf=None):
        if sf is None:
            if 'proband' in self.sid:
                proband_index = np.where(self.sid=='proband')[0][0]
            else:
                raise(ValueError('Cannot scale as no proband column found and no scale factor provided'))
            sf = np.std(self.gts[:, proband_index])
        if ma.is_masked(sf) or not np.isfinite(sf) or sf <= 0:
            raise ValueError('PGS scale factor must be finite and positive')
        # Rescale by observed proband PGS
        self.gts = self.gts / sf
        return sf

    def write(self, filename, scale=False, *, return_array=True, missing='nan', extra_fields=None):
        if scale:
            self.scale()
        if self.fams is None:
            raise ValueError('Family IDs are required to write a PGS file')
        header = ['FID', 'IID']
        pedigree_rows = None
        if self.ped is not None and self.par_status is not None:
            pedigree_rows = IdIndex(self.ped[:, 1]).lookup(self.ids)
            if np.any(pedigree_rows < 0):
                raise ValueError('Some scored individuals are missing from the pedigree')
            header.extend(['FATHER_ID', 'MOTHER_ID'])
        if extra_fields:
            header.extend(extra_fields)
        header.extend(self.sid.tolist())

        def columns(rows):
            metadata = [self.fams[rows], self.ids[rows]]
            if pedigree_rows is not None:
                parents = self.ped[pedigree_rows[rows], 2:4].astype(object)
                parents[self.par_status[rows] != 0] = 'NA'
                metadata.extend(parents.T)
            if extra_fields:
                for field in extra_fields.values():
                    column = field[rows]
                    if column.dtype.kind == 'f':
                        column = np.where(np.isfinite(column), column.astype(str), missing)
                    metadata.append(column)
            values = ma.asarray(self.gts[rows], dtype=float).filled(np.nan)
            if missing != 'nan':
                values = values.astype(str)
                values[values == 'nan'] = missing
            return np.column_stack((*metadata, values))

        print('Writing PGS to ' + str(filename))
        if return_array:
            output = np.vstack((header, columns(slice(None))))
            np.savetxt(filename, output, fmt='%s')
            return output
        if hasattr(filename, 'write'):
            handle = nullcontext(filename)
        elif str(filename).endswith('.gz'):
            handle = gzip.open(filename, 'wt')
        else:
            handle = open(filename, 'w')
        with handle as stream:
            stream.write(' '.join(header) + '\n')
            for start in range(0, len(self.ids), 8192):
                np.savetxt(stream, columns(slice(start, start + 8192)), fmt='%s')
    
    def compute_grandpar(self, r):
        # Check we have required information
        if self.ped is None:
            raise(ValueError('Pedigree needed for grandparental model'))
        if self.par_status is None:
            raise(ValueError('Parental genotype status needed to compute grandparents'))
        # Check pgs columns
        if 'paternal' in self.sid:
            paternal_index = np.where(self.sid=='paternal')[0][0]
        else:
            raise(ValueError('No paternal PGS column found'))
        if 'maternal' in self.sid:
            maternal_index = np.where(self.sid=='maternal')[0][0]
        else:
            raise(ValueError('No maternal PGS column found'))
        # Find individuals with both parents genotyped
        bpg = np.sum(self.par_status==0,axis=1)==2
        n_bpg = np.sum(bpg)
        print('Found '+str(n_bpg)+' individuals with both parents genotyped for which grandparental scores will be computed')
        ## Create grandparental PGS matrix
        gpar = np.zeros((self.gts.shape[0],4))
        gpar[:] = np.nan
        bpg_ped = self.ped[:0]
        if n_bpg:
            ped_dict = make_id_dict(self.ped, 1)
            bpg_ped = self.ped[np.fromiter((ped_dict[iid] for iid in self.ids[bpg]),
                                           dtype=np.intp, count=n_bpg)]
            score_rows = self.id_dict
            targets = np.fromiter((score_rows[iid] for iid in bpg_ped[:, 1]),
                                  dtype=np.intp, count=n_bpg)
            columns = (paternal_index, maternal_index)
            parent_means = np.mean(self.gts[bpg, :], axis=0)[list(columns)]
            data, mask = self.gts.data, ma.getmask(self.gts)
            for parent, score_column in enumerate(columns):
                relatives = np.fromiter((score_rows.get(iid, -1) for iid in bpg_ped[:, 2 + parent]),
                                        dtype=np.intp, count=n_bpg)
                observed = relatives >= 0
                output = slice(2 * parent, 2 * parent + 2)
                # Copy stored scores, as in assignment from the masked array
                # to the numeric output. Invalid values are masked below.
                gpar[targets[observed], output] = data[relatives[observed, None], columns]
                absent = targets[~observed]
                mean = parent_means[parent]
                # For masked scalars NumPy's scalar and vector expressions
                # can store different underlying values. Keep scalar rules there.
                if ma.is_masked(mean) or np.ndim(r):
                    exceptional, absent = absent, absent[:0]
                elif np.ndim(mask):
                    masked = mask[absent, score_column]
                    exceptional, absent = absent[masked], absent[~masked]
                else:
                    exceptional = ()
                if absent.size:
                    estimates = mean + (1 + r) * (data[absent, score_column] - mean) / 2.0
                    gpar[absent, output] = estimates[:, None]
                for row in exceptional:
                    gpar[row, output] = mean + (1 + r) * (self.gts[row, score_column] - mean) / 2.0
        ## Append to PGS matrix
        self.gts = ma.column_stack((self.gts, ma.masked_invalid(gpar)))
        self.sid = np.hstack((self.sid,np.array(['gpp','gmp','gpm','gmm'])))
        self.sid_dict = make_id_dict(self.sid)
        self.shape = self.gts.shape
        return bpg_ped
        
def _standardize(values):
    if values.size < 2:
        return np.full_like(values, np.nan)
    scale = values.std()
    return (values - values.mean()) / scale if scale > 0 else np.full_like(values, np.nan)


def opg_am_adj(pgi_imp, pgi_obs, r, n):
    decay = np.exp2(-np.asarray(n, dtype=float))
    coefficient = r * decay / (1 + r - r * decay)
    return coefficient * pgi_obs + (1 + coefficient) * pgi_imp


def npg_am_adj(r, n):
    return (1 + r) / (1 + (1 - np.exp2(1 - np.asarray(n, dtype=float))) * r)


@njit(cache=True)
def _pgs_profile_loglik(r, counts, group_sizes, moments):
    # Sibling contrasts have variance (1-r)/2 and the parent contrast
    # (when present) has variance 1-r. Only the normalized sibling and
    # parent means have a joint covariance, of dimension at most two.
    k = (1 + r) / 2
    residual = (1 - r) / 2
    total = 0.
    for group in range(len(counts)):
        ns, np_ = counts[group]
        n = group_sizes[group]
        sib_sq, parent_sq, cross, sib_contrast, parent_contrast = moments[group]
        if ns > 1:
            total += n * (ns - 1) * np.log(residual) + sib_contrast / residual
        if np_ == 2:
            parent_variance = 1 + r
            total += n * np.log(1 - r) + parent_contrast / (1 - r)
        else:
            parent_variance = 1.
        if np_ > 0:
            total += n * np.log(parent_variance) + parent_sq / parent_variance
        if ns > 0:
            if np_ > 0:
                slope = np.sqrt(ns * np_) * k / parent_variance
                conditional_variance = residual if np_ == 2 else residual * (1 + ns * k)
                sib_sq = sib_sq - 2 * slope * cross + slope**2 * parent_sq
            else:
                conditional_variance = residual + ns * k
            total += n * np.log(conditional_variance) + sib_sq / conditional_variance
    return total


@njit
def pgs_corr_matrix(r,is_sib_fam,is_parent_fam):
    n_sib = np.sum(is_sib_fam)
    n_par = np.sum(is_parent_fam)
    # Full matrix
    R = np.zeros((n_sib+n_par,n_sib+n_par), dtype=np.float64)
    np.fill_diagonal(R, 1.0)
    # sib submatrix
    r_sib = (1+r)/2
    R_sib = r_sib*np.ones((n_sib,n_sib),dtype=np.float64)
    np.fill_diagonal(R_sib,1.0)
    R[0:n_sib,0:n_sib] = R_sib
    # sib to parent
    if n_par>0:
        R[0:n_sib,n_sib:(n_sib+n_par)] = r_sib
        R[n_sib:(n_sib+n_par),0:n_sib] = r_sib
    # parent-to-parent
    if n_par>1:
        R[n_sib+n_par-1,n_sib+n_par-2] = r
        R[n_sib+n_par-2,n_sib+n_par-1] = r
    # return 
    return R

@njit
def pgs_corr_likelihood_fam(r,pg_fam,is_sib_fam,is_parent_fam):
    sib_or_parent = np.logical_or(is_sib_fam,is_parent_fam)
    R = pgs_corr_matrix(r,is_sib_fam,is_parent_fam)
    slogdet_R = np.linalg.slogdet(R)
    pg_vec = pg_fam[sib_or_parent].reshape((np.sum(sib_or_parent),1))
    L_fam = slogdet_R[0]*slogdet_R[1]+pg_vec.T @ np.linalg.inv(R) @ pg_vec
    return L_fam[0,0]

@njit(parallel=True)
def pgs_corr_likelihood(r,pgs_fam,is_sib,is_parent):
    L = 0.0
    for i in prange(pgs_fam.shape[0]):
        L += pgs_corr_likelihood_fam(r, pgs_fam[i,:], is_sib[i,:], is_parent[i,:])
    return L

def pgs_cor_lik(r, *args):
    pgs_fam, is_sib, is_parent = args
    return pgs_corr_likelihood(r[0], pgs_fam, is_sib, is_parent)

def simulate_r_inf(r, nfam, nsib, npar):
    is_sib = np.zeros((nfam,nsib+npar),dtype=np.bool_)
    is_sib[:,0:nsib] = True
    is_parent = np.zeros((nfam,nsib+npar),dtype=np.bool_)
    is_parent[:,nsib:(nsib+npar)] = True
    R = pgs_corr_matrix(r,is_sib[0,:],is_parent[0,:])
    pgs_fam = np.random.multivariate_normal(np.zeros((nsib+npar)), R, size=nfam)
    # correlation between parents
    if npar==2:
        bpg = np.ones((nfam),dtype=bool)
    else:
        bpg = np.zeros((nfam),dtype=bool)
    n_bpg = np.sum(bpg)
    if n_bpg>0:
        r_bpg = np.corrcoef(pgs_fam[:,nsib],pgs_fam[:,nsib+1])[0,1]
    else:
        r_bpg = 0
    # Correlation from sibs
    if nsib>1:
        sib_2 = np.ones((nfam),dtype=bool)
    else:
        sib_2 = np.zeros((nfam),dtype=bool)
    n_sib_2 = np.sum(sib_2)
    if n_sib_2>0:
        r_sib = 2*np.corrcoef(pgs_fam[sib_2,0],pgs_fam[sib_2,1])[0,1]-1
    else:
        r_sib = 0
    # Initialize at weighted average
    r_init = n_bpg*r_bpg+n_sib_2*r_sib
    r_init = r_init/(n_bpg+n_sib_2)
    # Find MLE
    optimized = fmin_l_bfgs_b(func=pgs_cor_lik, x0=r_init,
                            args=(pgs_fam, is_sib, is_parent),
                            approx_grad=True,
                            bounds=[(-0.999,0.999)])
    return np.array([r_init,optimized[0][0]])

def fit_pgs_model(y, pg, ngen, ibdrel_path=None, covariates=None, fit_sib=False, parsum=False, gparsum=False, outprefix=None, sparse_thresh=0.025, return_fit=False, sample_ids=None, write_effects=True):
    if ngen not in (1, 2, 3):
        raise ValueError('ngen must be 1, 2, or 3')
    if not np.array_equal(y.ids, pg.ids):
        pg.filter_ids(y.ids)
        y.filter_ids(pg.ids)
    if covariates is not None and not np.array_equal(pg.ids, covariates.ids):
        covariates.filter_ids(pg.ids)
        if not np.array_equal(pg.ids, covariates.ids):
            raise ValueError('Covariates are required for every PGS individual in the analysis')

    pg_cols = ['proband']
    score_sums = {}
    if ngen == 1:
        print('Fitting 1 generation model (proband only)')
    else:
        if fit_sib:
            if 'sibling' not in pg.sid:
                raise ValueError('Sibling PGS not found (use --fit_sib when calculating PGS)')
            pg_cols.append('sibling')
        if parsum:
            pg_cols.append('parental')
            if {'paternal', 'maternal'}.issubset(pg.sid):
                score_sums['parental'] = ('paternal', 'maternal')
            elif 'parental' not in pg.sid:
                raise ValueError('Maternal and paternal PGS not found so cannot sum (--parsum option given)')
        else:
            pg_cols.extend(('paternal', 'maternal'))
        if ngen == 2:
            print('Fitting 2 generation model (proband and observed/imputed parents)')
        else:
            print('Fitting 3 generation model: observed proband and observed parents, and observed/imputed grandparents')
            if gparsum:
                pg_cols.extend(('gp', 'gm'))
                if {'gpp', 'gmp', 'gpm', 'gmm'}.issubset(pg.sid):
                    score_sums.update(gp=('gpp', 'gmp'), gm=('gpm', 'gmm'))
                elif not {'gp', 'gm'}.issubset(pg.sid):
                    raise ValueError('Grandparental PGSs not found so cannot sum (--gparsum option given)')
            else:
                pg_cols.extend(('gpp', 'gpm', 'gmp', 'gmm'))
    fit = make_and_fit_model(y, pg, pg_cols, ibdrel_path=ibdrel_path,
                             covariates=covariates, sparse_thresh=sparse_thresh,
                             return_fit=True, sample_ids=sample_ids, score_sums=score_sums)
    alpha, alpha_cols = fit['alpha'], fit['cols']
    # Save to file
    if outprefix is not None:
        write_estimates(str(outprefix)+'.'+str(ngen), alpha, alpha_cols, write_effects=False)
        if write_effects:
            write_pgs_effects(outprefix, {ngen: (alpha, alpha_cols)})
    return fit if return_fit else (alpha, alpha_cols)

def make_and_fit_model(y, pg, pg_cols, ibdrel_path=None, covariates=None, sparse_thresh=0.025,
                       return_fit=False, sample_ids=None, score_sums=None):
    score_sums = {} if score_sums is None else score_sums
    score_columns = []
    for name in pg_cols:
        sources = score_sums.get(name, (name,))
        if any(source not in pg.sid_dict for source in sources):
            raise ValueError('Required PGS column not found: ' + name)
        col = ma.asarray(pg.gts[:, pg.sid_dict[sources[0]]], dtype=float).filled(np.nan)
        for source in sources[1:]:
            col = col + ma.asarray(pg.gts[:, pg.sid_dict[source]], dtype=float).filled(np.nan)
        score_columns.append(col)
    X = np.column_stack(score_columns)
    if covariates is not None:
        X = np.hstack((ma.asarray(covariates.gts, dtype=float).filled(np.nan), X))
        X_cols = np.hstack((['intercept'], covariates.sid, pg_cols))
    else:
        X_cols = np.hstack((['intercept'], pg_cols))
    response = ma.asarray(y.gts[:, 0], dtype=float).filled(np.nan)
    no_NA = np.all(np.isfinite(X), axis=1) & np.isfinite(response)
    if sample_ids is not None:
        no_NA &= np.isin(pg.ids, sample_ids)
    n = int(no_NA.sum())
    print(f'Sample size: {n}')
    if n <= X.shape[1] + 1:
        raise ValueError('Too few complete PGS and phenotype observations for this model')
    family_labels = pg.fams[no_NA]
    sample_ids = pg.ids[no_NA]
    components = []
    if ibdrel_path is not None:
        components = make_grms(family_labels, ibdrel_path=ibdrel_path,
                               id_dict=make_id_dict(sample_ids), keep=sample_ids,
                               sparse_thresh=sparse_thresh)
    slmm_model = slmm.LinearMixedModel(response[no_NA], varcomp_arr_lst=components,
                                       covar_X=X[no_NA], add_intercept=True,
                                       family_labels=family_labels if ibdrel_path is None else None)
    # Optimize Lmm
    print('Optimizing linear mixed model')
    slmm_model.scipy_optimize()
    # Print variance components
    varcomps = list(i for i in slmm_model.varcomps)
    vcomp_index=0
    print('Variance components (after projecting out PGS and covariates):')
    if ibdrel_path is not None:
        print(f'GRM variance component: {varcomps[vcomp_index]:.3f}')
        print(f'Variance explained by GRM: {varcomps[vcomp_index] / np.sum(varcomps) * 100:.1f}%')
        vcomp_index+=1
    print(f'Sibling variance component: {varcomps[vcomp_index]:.3f}')
    print(f'Variance explained by sibling component: {varcomps[vcomp_index] / np.sum(varcomps) * 100:.1f}%')
    print(f'Total variance: {np.sum(varcomps):.3f}')
    # Print implied sibling correlation
    if ibdrel_path is None:
        print(f'Implied sibling correlation: {varcomps[0] / np.sum(varcomps):.3f}')
    else:
        print(f'Implied sibling correlation: {(0.5*varcomps[0] + varcomps[1]) / np.sum(varcomps):.3f}')
    # Compute estimates
    ZT_Vinv_Z_imp = slmm_model.Z.T @ slmm_model.Vinv_Z
    alpha = [np.linalg.solve(ZT_Vinv_Z_imp, slmm_model.Z.T @ slmm_model.Vinv_y), np.linalg.inv(ZT_Vinv_Z_imp)]
    if return_fit:
        return dict(alpha=alpha, cols=X_cols, ids=pg.ids[no_NA].copy(),
                    model=slmm_model)
    return alpha, X_cols


def pgs_model_cross_covariance(population_fit, direct_fit):
    """Sampling covariance between two GLS fits on the same individuals.

    Let A_j = (X_j' V_j^-1 X_j)^-1 X_j' V_j^-1. The residual from
    the full, two-generation model is shared by both fits; omitted parental
    contributions in the population residual are assumed orthogonal to it.
    Therefore Cov(b_1, b_2) = A_1 V_2 A_2'. Since V_2 A_2' = X_2 C_2,
    this needs only sparse solves already performed during fitting. It also
    works when separately estimated variance components are not proportional.

    The returned matrix has population-model rows and direct-model columns.
    Variance-component estimation uncertainty is ignored, as in the existing
    GLS standard errors. The model-specific marginal variances remain C_1
    and C_2; geometric-mean scaling of residual variances is not appropriate.
    """
    if not np.array_equal(population_fit['ids'], direct_fit['ids']):
        raise ValueError('PGS ratio models must use the same individuals in the same order')
    model_1, model_2 = population_fit['model'], direct_fit['model']
    if not np.array_equal(model_1.y, model_2.y):
        raise ValueError('PGS ratio models must use the same phenotype and scale')
    covariance_1, covariance_2 = population_fit['alpha'][1], direct_fit['alpha'][1]
    return covariance_1 @ (model_1.Vinv_Z.T @ model_2.Z) @ covariance_2


def direct_population_ratio(population_fit, direct_fit, outprefix=None, write_effects=True):
    """Estimate the 2-gen/1-gen proband coefficient ratio and delta-method SE.

    Uses the marginal variance from each fitted model and their shared-error
    covariance. A weak denominator is flagged because the delta approximation
    can be inaccurate near zero. Substantially non-positive-semidefinite
    fitted covariance estimates are flagged and produce an undefined SE.
    With outprefix, writes the cross-model covariance matrix and one effects table
    containing both models and the ratio, unless write_effects is False.
    """
    cross = pgs_model_cross_covariance(population_fit, direct_fit)
    pop_index = list(population_fit['cols']).index('proband')
    direct_index = list(direct_fit['cols']).index('proband')
    population = float(population_fit['alpha'][0][pop_index])
    direct = float(direct_fit['alpha'][0][direct_index])
    pop_var = float(population_fit['alpha'][1][pop_index, pop_index])
    direct_var = float(direct_fit['alpha'][1][direct_index, direct_index])
    covariance = float(cross[pop_index, direct_index])
    joint = np.array([[pop_var, covariance], [covariance, direct_var]])
    result = dict(ratio=np.nan, se=np.nan, direct=direct, population=population,
                  direct_se=np.sqrt(direct_var), population_se=np.sqrt(pop_var),
                  covariance=covariance,
                  sampling_correlation=covariance / np.sqrt(pop_var * direct_var),
                  n=len(population_fit['ids']), status='ok',
                  method='GLS_shared_full_model_residual_delta')
    if not np.all(np.isfinite(joint)) or min(pop_var, direct_var) <= 0:
        result['status'] = 'invalid_covariance'
    elif np.linalg.eigvalsh(joint)[0] < -1e-10 * max(pop_var, direct_var):
        result['status'] = 'inconsistent_marginal_covariance'
    if not np.isfinite(direct):
        result['status'] = 'invalid_direct_coefficient'
    elif population == 0 or not np.isfinite(population):
        result['status'] = 'undefined_zero_denominator'
    else:
        result['ratio'] = direct / population
        if result['status'] == 'ok':
            gradient = np.array([-direct / population ** 2, 1.0 / population])
            variance = float(gradient @ joint @ gradient)
            result['se'] = np.sqrt(max(0.0, variance))
            if abs(population) < 1.96 * np.sqrt(pop_var):
                result['status'] = 'weak_denominator'
    if result['status'] != 'ok':
        warnings.warn('Direct/population PGS ratio: ' + result['status'], RuntimeWarning)
    print('Direct/population PGS ratio: {} (SE {}); {}'.format(
        result['ratio'], result['se'], result['status']))
    if outprefix is not None:
        outprefix = str(outprefix)
        Path(outprefix).parent.mkdir(parents=True, exist_ok=True)
        cross_out = np.vstack((
            np.hstack((['term'], direct_fit['cols'])),
            np.column_stack((population_fit['cols'], cross))))
        np.savetxt(outprefix + '.1_2.cross_vcov.txt', cross_out, fmt='%s', delimiter='\t')
        if write_effects:
            write_pgs_effects(outprefix, {
                1: (population_fit['alpha'], population_fit['cols']),
                2: (direct_fit['alpha'], direct_fit['cols']),
            }, ratio=result)
    return result


def fit_pgs_model_pair(y, pg, write_effects=True, **kwargs):
    """Fit both generations on the full model's complete cases and their ratio.

    The full model is fitted first so absent parental scores cannot change the
    sample used for the population coefficient. Existing return values are
    retained; output combines both models and the ratio in one effects table.
    """
    direct_fit = fit_pgs_model(y, pg, 2, return_fit=True, write_effects=False, **kwargs)
    population_kwargs = dict(kwargs, sample_ids=direct_fit['ids'])
    population_fit = fit_pgs_model(y, pg, 1, return_fit=True, write_effects=False,
                                    **population_kwargs)
    ratio = direct_population_ratio(population_fit, direct_fit,
                                    outprefix=kwargs.get('outprefix'),
                                    write_effects=write_effects)
    return population_fit, direct_fit, ratio

def write_pgs_effects(outprefix, models, ratio=None, adjusted=None):
    """Write all requested coefficient estimates and SEs to one table.

    models maps generation numbers to the (alpha, column_names) return values
    of fit_pgs_model. Optional adjusted is the (estimates, SEs) pair returned
    by am_adj_2gen. Covariance matrices are written separately by the fitters.
    """
    rows = []
    for generation in sorted(models):
        alpha, cols = models[generation]
        for name, estimate, se in zip(cols, alpha[0], np.sqrt(np.diag(alpha[1]))):
            statistic = '{}.{}'.format(generation, name) if generation != '' else str(name)
            rows.append((statistic, estimate, se))
    if ratio is not None:
        rows.append(('direct_population_ratio', ratio['ratio'], ratio['se']))
    if adjusted is not None:
        estimates, ses = adjusted
        for name in ('delta', 'alpha', 'rk', 'k', 'r', 'h2_eq', 'rho',
                     'alpha_delta', 'v_eta_delta'):
            rows.append(('am_adj.' + name, estimates[name], ses[name]))
    outprefix = str(outprefix)
    Path(outprefix).parent.mkdir(parents=True, exist_ok=True)
    print('Saving effect estimates to ' + outprefix + '.effects.txt')
    with open(outprefix + '.effects.txt', 'w') as output:
        output.write('statistic\test\tSE\n')
        for name, estimate, se in rows:
            values = [str(float(value)) if np.isfinite(value) else 'NA'
                      for value in (estimate, se)]
            output.write('\t'.join([name] + values) + '\n')


def write_estimates(outprefix, alpha, cols, write_effects=True):
    """Write a model covariance, optionally with its coefficient table."""
    outprefix = str(outprefix)
    Path(outprefix).parent.mkdir(parents=True, exist_ok=True)
    if write_effects:
        write_pgs_effects(outprefix, {'': (alpha, cols)})
    cols = cols.reshape((cols.shape[0],1))
    vcols = np.zeros((1,cols.shape[0]+1),dtype=cols.dtype)
    vcols[0,1:vcols.shape[1]] = cols[:,0]
    alpha_cov_out = np.vstack((vcols, np.hstack((cols,alpha[1]))))
    print('Saving sampling variance-covariance matrix to '+outprefix+ '.vcov.txt')
    np.savetxt(outprefix+ '.vcov.txt',alpha_cov_out, fmt='%s')

def make_grms(fams, ibdrel_path=None, id_dict=None, keep=None, sparse_thresh=0.05):
    if ibdrel_path is not None:
        grm_data, grm_row_ind, grm_col_ind = slmm.build_ibdrel_arr(
            ibdrel_path, id_dict=id_dict, keep=keep, thres=sparse_thresh)
    ## Build sparse sib GRM
    sib_data, sib_row_ind, sib_col_ind = slmm.build_sib_arr(fams)
    ## GRM list
    if 'grm_data' in locals():
        varcomp_lst = (
            (grm_data, grm_row_ind, grm_col_ind),
            (sib_data, sib_row_ind, sib_col_ind),
        )
    else:
        varcomp_lst = (
            (sib_data, sib_row_ind, sib_col_ind),
        )
    return varcomp_lst

######## Assortative mating adjustment in two-generation model ###########

def h2f_parse(h2f_str):
    h2f_split = h2f_str.split(',')
    if not len(h2f_split)==2:
        raise(ValueError('Invalid h2f input. Please use estimate,se format, such as 0.5,0.01.'))
    h2f = float(h2f_split[0])
    h2f_se = float(h2f_split[1].split('\n')[0])
    return h2f, h2f_se

def am_adj_2gen_calc(delta, delta_se, ab, ab_se, r_delta_ab, h2f, h2f_se, rk, rk_se, is_beta=False, verbose=True):
    # Get estimates
    if is_beta:
        estimates = v_eta_delta(delta, delta_se, h2f, h2f_se, rk, beta=ab)
        estimates['beta'] = ab
    else:
        estimates = v_eta_delta(delta, delta_se, h2f, h2f_se, rk, alpha=ab)
        estimates['alpha'] = ab
    estimates['rk'] = rk
    estimates['delta'] = delta
    
    # Get ses
    ses = {'rk':rk_se,
           'k':k_se(delta, delta_se, h2f, h2f_se, rk, rk_se),
           'r':r_se(delta, delta_se, h2f, h2f_se, rk, rk_se),
           'h2_eq':h2eq_se(delta, delta_se, h2f, h2f_se, rk, rk_se),
           'rho':rho_se(delta, delta_se, h2f, h2f_se, rk, rk_se),
           'delta':delta_se,
           'v_eta_delta':se_v_eta_delta(delta, delta_se, ab, ab_se, r_delta_ab, h2f, h2f_se, rk, rk_se, is_beta=is_beta)}
    if is_beta:
        ses['alpha_delta'] = se_alpha_from_beta(delta, delta_se, ab, ab_se, r_delta_ab, h2f, h2f_se, rk, rk_se)
        ses['beta'] = ab_se
        ses['r_delta_beta'] = r_delta_ab
    else:
        ses['alpha_delta'] = se_alpha_from_alpha(delta, delta_se, ab, ab_se, r_delta_ab, h2f, h2f_se, rk, rk_se)
        ses['alpha'] = ab_se
        ses['r_delta_alpha'] = r_delta_ab
    # Print
    if verbose:
        for par in ['rk','k','r','h2_eq','rho','alpha_delta','v_eta_delta']:
            print(par+': '+str(round(estimates[par],4))+' ('+str(round(ses[par],4))+')')
    # Return
    return estimates, ses

def write_2gen_adj_ests(estimates,ses, outprefix=''):
    pars = np.array(['delta','alpha','rk','k','r','h2_eq','rho','alpha_delta','v_eta_delta'])
    outarray = np.zeros((pars.shape[0],2))
    parcount = 0
    for par in pars:
        outarray[parcount,:] = [estimates[par],ses[par]]
        parcount += 1
    outarray = np.hstack((pars.reshape((pars.shape[0],1)),outarray))
    outarray = np.vstack((np.array(['parameter','estimate','SE']).reshape((1,3)),outarray))
    np.savetxt(outprefix+'.am_adj_pars.txt',outarray,fmt='%s')
    return outarray

def am_adj_2gen(estimates, estimate_cols, h2f, h2f_se, rk=None, rk_se=None, pg=None, y_std=1, pg_std=1):
    """
    Adjust 2-generation model results for assortative mating (assuming equilibrium)
    """
    ##### Check we have r, or a pg object to estimate r with #####
    if pg is None:
        if rk is None:
            raise(ValueError('Need estimate of correlation between parents PGIs if not providing pg object to use to estimate'))
        if rk_se is None:
            raise(ValueError('Need standard error of correlation between parents PGIs if not providing pg object to use to estimate')) 
    ##### Find estimates and their sampling variance-covariance #####
    if 'proband' in estimate_cols:
        proband_index = np.where(estimate_cols=='proband')[0][0]
    else:
        raise(ValueError('Proband coefficient (direct effect) estimate needed for adjustment'))
    # If separate maternal and paternal NTC estimates, take average
    if 'paternal' in estimate_cols and 'maternal' in estimate_cols:
        paternal_index = np.where(estimate_cols=='paternal')[0][0]
        maternal_index = np.where(estimate_cols=='maternal')[0][0]
        est_cols = [proband_index, paternal_index, maternal_index]
        estimate = estimates[0][est_cols].reshape((3,1))
        estimate_cov = estimates[1][np.ix_(est_cols,est_cols)]
        A =  np.array([[1,0,0],[0,0.5,0.5]])
        estimate = A @ estimate
        estimate_cov = A @ estimate_cov @ A.T
    elif 'parental' in estimate_cols:
        est_cols = [proband_index, np.where(estimate_cols=='parental')[0][0]]
        estimate = estimates[0][est_cols].reshape((2,1))
        estimate_cov = estimates[1][np.ix_(est_cols,est_cols)]
    else:
        raise(ValueError('Need parental NTC estimate(s) for adjustment')) 
    # Adjust for non-normalized pgs/phenotype
    estimate = estimate*pg_std/y_std
    estimate_cov = estimate_cov*((pg_std/y_std)**2)
    ##### Estimate correlation between parents' PGIs ######
    if rk is None:
        rk, rk_se, _ = pg.estimate_r(parents_only=True)
    if rk_se is None or not np.isfinite(rk_se) or rk_se < 0 or not np.isfinite(rk):
        raise ValueError('Provide a finite parental PGS correlation and SE with --rk when they cannot be estimated')
    ##### Estimate equilibrium quantities ######
    print('Computing equilibrium adjusted quantities')
    adj_estimates, adj_ses = am_adj_2gen_calc(estimate[0,0], np.sqrt(estimate_cov[0,0]), 
                                              estimate[1,0], np.sqrt(estimate_cov[1,1]),
                                              estimate_cov[0,1]/np.sqrt(estimate_cov[0,0]*estimate_cov[1,1]), 
                                              h2f, h2f_se, rk, rk_se, verbose=True)
    return adj_estimates, adj_ses
