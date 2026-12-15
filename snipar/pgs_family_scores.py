"""Score observed relatives and transmitted haplotypes for robust PGS analysis."""

from contextlib import contextmanager
from tempfile import TemporaryDirectory

import numpy as np

from snipar.observed import allele_stats, open_observed
from snipar.pgs import pgarray
from snipar.read.bgen import bgen_is_phased
from snipar.read.family import IdIndex, observed_family_rows
from snipar.read.variants import observed_variant_indices
from snipar.resources import plan_batches
from snipar.utilities import open_bgen


DIPLOID_SCORE_COLUMNS = ('proband', 'sibship', 'paternal', 'maternal')
HAPLOTYPE_SCORE_COLUMNS = ('paternal_haplotype', 'maternal_haplotype')
ROBUST_SCORE_COLUMNS = DIPLOID_SCORE_COLUMNS + HAPLOTYPE_SCORE_COLUMNS


def all_bgen_phased(files):
    """Check whether every BGEN input supplies phase for the family designs."""
    for file in files:
        with open_bgen(file) as reader:
            if not bgen_is_phased(reader, 0):
                return False
    return True


def add_robust_scores(left, right):
    """Add chromosome scores and retain observed parent status from either file."""
    combined = left.add(right)
    left_rows, right_rows = (IdIndex(part.ids).lookup(combined.ids) for part in (left, right))
    left_ped = left.ped[IdIndex(left.ped[:, 1]).lookup(combined.ids)]
    right_ped = right.ped[IdIndex(right.ped[:, 1]).lookup(combined.ids)]
    if not np.array_equal(left_ped, right_ped):
        raise ValueError('The pedigrees for robust PGS must agree across chromosome files')
    combined.par_status = np.minimum(left.par_status[left_rows], right.par_status[right_rows])
    return combined


def _score_observed(source, rows, children, markers, weights, batch_size):
    """Center on proband dosages and score each relevant genotyped sample once."""
    _, width = plan_batches(len(markers), 25 * len(rows), batch_size=batch_size,
                            fixed_bytes=source.fixed_bytes + 32 * len(rows) + 8 * len(markers))
    means = np.empty(len(markers))
    scores = np.zeros(len(rows))
    called = np.zeros(len(rows), dtype=bool)
    for first in range(0, len(markers), width):
        block = slice(first, first + width)
        dosage = source.read(rows, markers[block])
        totals, counts = allele_stats(dosage[children])
        center = np.divide(totals, counts, out=np.full(len(counts), np.nan), where=counts > 0)
        means[block] = center
        valid = np.isfinite(dosage) & (dosage >= 0) & np.isfinite(center)
        scores += np.where(valid, dosage - center, 0.) @ weights[block]
        called |= valid.any(axis=1)
    scores[~called] = np.nan
    return scores, means


def _pattern_path(pattern, source, chromosome):
    if pattern is None or '@' not in str(pattern):
        return pattern
    if not chromosome:
        from snipar.ibd import _input_chromosome

        chromosome = _input_chromosome(source, None)
    return str(pattern).replace('@', str(chromosome))


@contextmanager
def _labeled_haplotypes(path):
    if path is None:
        yield None
        return
    from snipar.pgs_origin import validate_paternal_maternal_input

    validate_paternal_maternal_input(path)
    if str(path).endswith('.bgen'):
        with open_bgen(path) as reader:
            yield reader
    else:
        from snipar.vcf import convert_vcf

        with TemporaryDirectory(prefix='snipar-pgs-origin-') as directory:
            staged = convert_vcf(path, directory, output='phased', min_quality={})
            if len(staged.chromosomes) != 1:
                raise ValueError('Supply one chromosome per --parent-origin file')
            with open_bgen(staged.bgen + '.bgen') as reader:
                yield reader


def compute_robust_scores(weights, pedigree, *, bedfile=None, bgenfile=None, ids=None,
                          parent_origin=None, parent_origin_map=None, chromosome=None,
                          batch_size=None, num_threads=1, phased=True):
    """Return one chromosome's observed-family and haplotype scores."""
    from snipar.pgs_origin import score_parental_haplotypes

    with open_observed(bedfile, bgenfile, num_threads=num_threads) as source:
        markers = observed_variant_indices(source.sid, weights.snp_ids, preserve_order=True)
        if not len(markers):
            return None
        if source.bed:
            alleles = np.column_stack((source.reader.allele_1[markers], source.reader.allele_2[markers]))
        else:
            reader = source.reader
            pairs = reader.read_allele_ids(markers) if hasattr(reader, 'read_allele_ids') else reader.allele_ids[markers]
            biallelic = np.char.count(pairs, ',') == 1
            markers = markers[biallelic]
            if not len(markers):
                return None
            alleles = np.asarray([pair.split(',') for pair in pairs[biallelic]])
        match, effects = weights._align_weights(source.sid[markers], alleles)
        if not len(match):
            return None
        markers = markers[match]
        cohort, children, parents, sib_rows, sib_groups, groups = observed_family_rows(pedigree, source.ids, ids, phased)
        if not len(children):
            raise ValueError('No genotyped individuals meet the family requirements for robust PGS')
        has_parent = parents >= 0
        needed = np.unique(np.concatenate((children, parents[has_parent], sib_rows)))
        child_index = np.searchsorted(needed, children)
        dosage_scores, means = _score_observed(source, needed, child_index, markers, effects, batch_size)

        columns = ROBUST_SCORE_COLUMNS if phased else DIPLOID_SCORE_COLUMNS
        output = np.full((len(children), len(columns)), np.nan)
        output[:, 0] = dosage_scores[child_index]
        output[:, 2:4][has_parent] = dosage_scores[np.searchsorted(needed, parents[has_parent])]
        if len(sib_rows):
            scores = dosage_scores[np.searchsorted(needed, sib_rows)]
            valid = np.isfinite(scores)
            totals = np.bincount(sib_groups[valid], weights=scores[valid], minlength=sib_groups.max() + 1)
            counts = np.bincount(sib_groups[valid], minlength=len(totals))
            has_sibling = (groups >= 0) & (counts[groups] > 1)
            output[has_sibling, 1] = totals[groups[has_sibling]] / counts[groups[has_sibling]]

        if phased and has_parent.any() and (parent_origin is not None or not source.bed and source.phased):
            path = _pattern_path(parent_origin, source, chromosome)
            with _labeled_haplotypes(path) as labeled:
                output[:, 4:] = score_parental_haplotypes(
                    source, children, parents, markers, effects, means, labeled_bgen=labeled,
                    mapfile=parent_origin_map, chromosome_fallback=chromosome,
                    batch_size=batch_size, num_threads=num_threads,
                )
    return pgarray(output, cohort[:, 1], sid=np.asarray(columns), fams=cohort[:, 0],
                   par_status=(parents < 0).astype(np.int8), ped=cohort)
