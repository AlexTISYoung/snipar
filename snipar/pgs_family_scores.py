"""Score observed relatives and transmitted haplotypes for robust PGS analysis."""

from contextlib import contextmanager
from tempfile import TemporaryDirectory

import numpy as np

from snipar.observed import allele_stats, open_observed
from snipar.pgs import pgarray
from snipar.pgs_shared import SharedBlock, SharedScores, family_rows, matched_weights
from snipar.read.bgen import all_bgen_phased
from snipar.read.family import IdIndex, observed_family_rows
from snipar.read.variants import observed_variant_indices
from snipar.resources import plan_batches
from snipar.utilities import open_bgen


DIPLOID_SCORE_COLUMNS = ('proband', 'sibship', 'paternal', 'maternal')
HAPLOTYPE_SCORE_COLUMNS = ('paternal_haplotype', 'maternal_haplotype')
ROBUST_SCORE_COLUMNS = DIPLOID_SCORE_COLUMNS + HAPLOTYPE_SCORE_COLUMNS


def add_robust_scores(left, right):
    """Add chromosome scores and retain observed parent status from either file."""
    combined = left.add(right)
    left_rows, right_rows = (IdIndex(part.ids).lookup(combined.ids) for part in (left, right))
    left_ped = left.ped[IdIndex(left.ped[:, 1]).lookup(combined.ids)]
    right_ped = right.ped[IdIndex(right.ped[:, 1]).lookup(combined.ids)]
    if not np.array_equal(left_ped, right_ped):
        raise ValueError('The pedigrees for robust PGS must agree across chromosome files')
    combined.par_status = np.minimum(left.par_status[left_rows], right.par_status[right_rows])
    changed = (left.par_status[left_rows] != right.par_status[right_rows]).any(axis=1)
    combined.shared = left.shared.combine(right.shared, left_rows, right_rows, changed)
    return combined


def _score_observed(source, rows, children, markers, weights, batch_size, shared, relatives):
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
        if shared is not None:
            child_rows, parent_rows = relatives
            shared.add(dosage, np.arange(len(center)), child_rows, parent_rows,
                       np.empty((0, 0), dtype=np.int8), weights[block], center, block)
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
                          batch_size=None, num_threads=1, phased=True, seen=None):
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
        # A selected child's unreported siblings still contribute to the common mask.
        members, par, family = family_rows(children, parents, groups, sib_rows, sib_groups)
        oriented = phased and (parent_origin is not None or not source.bed and source.phased)
        centers, mass = matched_weights(weights, source.sid[markers], effects, seen)
        sums = np.zeros((len(children), 7))
        use_phase = (par >= 0).any(axis=1) & oriented
        diploid = np.flatnonzero(~use_phase)
        shared, relatives = None, None
        if len(diploid):
            shared = SharedBlock(family, diploid, sums, centers, mass)
            relatives = (np.searchsorted(needed, members[diploid]),
                         np.where(par[diploid] < 0, -1, np.searchsorted(needed, par[diploid])))
        dosage_scores, means = _score_observed(source, needed, child_index, markers, effects,
                                               batch_size, shared, relatives)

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

        if use_phase.any():
            path = _pattern_path(parent_origin, source, chromosome)
            shared = SharedBlock(family, np.flatnonzero(use_phase), sums, centers, mass)
            with _labeled_haplotypes(path) as labeled:
                output[:, 4:] = score_parental_haplotypes(
                    source, members, par, markers, effects, means, labeled_bgen=labeled,
                    mapfile=parent_origin_map, chromosome_fallback=chromosome,
                    batch_size=batch_size, num_threads=num_threads, shared=shared,
                )[:len(children)]
    result = pgarray(output, cohort[:, 1], sid=np.asarray(columns), fams=cohort[:, 0],
                     par_status=(parents < 0).astype(np.int8), ped=cohort)
    metric = 'weight' if centers is None else 'loading'
    result.shared = SharedScores(sums, len(weights.weights), metric, oriented)
    return result
