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
    # Chromosomes typically use one ordered roster. Avoid reindexing all
    # families for every PC unless the samples or their order changed.
    if (np.array_equal(left.ids, right.ids) and np.array_equal(left.ped[:, 1], left.ids)
            and np.array_equal(right.ped[:, 1], right.ids)):
        left_rows = right_rows = slice(None)
        left_ped, right_ped = left.ped, right.ped
    else:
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
    """Read each dosage block once, multiplying by all aligned weight columns."""
    n_scores = weights.shape[1]
    fixed = source.fixed_bytes + (32 + 18 * n_scores) * len(rows) + 8 * len(markers)
    _, width = plan_batches(len(markers), 25 * len(rows) + 40 * n_scores,
                            batch_size=batch_size, fixed_bytes=fixed)
    means = np.empty(len(markers))
    scores = np.zeros((len(rows), n_scores))
    called = np.zeros(scores.shape, dtype=bool)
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
        # A called marker with zero weight for one score cannot rescue
        # that score if all its own markers were missing.
        active = weights[block] != 0
        if active.all():
            called |= valid.any(axis=1)[:, None]
        else:
            called |= valid @ active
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


def _aligned_panel(source, panel, seen):
    """Return the union of matched sites with per-axis effects and coverage.

    A zero in the effect matrix excludes that site from one particular score.
    Unmatched sites still contribute to that score's coverage denominator.
    """
    requested = panel[0].snp_ids
    if any(w.snp_ids is not requested and not np.array_equal(w.snp_ids, requested)
           for w in panel[1:]):
        requested = np.asarray(list(dict.fromkeys(s for w in panel for s in w.snp_ids)))
    markers = observed_variant_indices(source.sid, requested, preserve_order=True)
    if not len(markers):
        return None
    reader = source.reader
    if source.bed:
        alleles = np.column_stack((reader.allele_1[markers], reader.allele_2[markers]))
    else:
        pairs = reader.read_allele_ids(markers) if hasattr(reader, 'read_allele_ids') else reader.allele_ids[markers]
        biallelic = np.char.count(pairs, ',') == 1
        markers = markers[biallelic]
        if not len(markers):
            return None
        alleles = np.asarray([pair.split(',') for pair in pairs[biallelic]])
    ids = source.sid[markers]
    effects = np.zeros((len(markers), len(panel)))
    centers = np.full_like(effects, np.nan)
    mass = np.zeros_like(effects)
    previous = None
    for axis, weights in enumerate(panel):
        # Dense columns of the same table share the ID index and allele pairs.
        # A different file or a different set of nonzero rows needs its own match.
        if (previous is None or weights.snp_dict is not previous.snp_dict
                or weights.alleles is not previous.alleles):
            match, index, sign = weights._align_markers(ids, alleles)
            previous = weights
        if not len(match):
            continue
        freq, fraction = matched_weights(weights, index, sign, seen[axis])
        effects[match, axis] = weights.weights[index] * sign
        mass[match, axis] = fraction
        if freq is not None:
            centers[match, axis] = freq

    used = (effects != 0).any(axis=1)
    if not used.any():
        return None
    if not used.all():
        markers, effects, centers, mass = (a[used] for a in (markers, effects, centers, mass))
    return markers, effects, centers, mass


def _family_output(scores, child_index, parents, groups, siblings, sib_groups, needed, columns):
    """Assemble the ordinary PGS fields, counting callable siblings per score."""
    output = np.full((len(child_index), len(columns)), np.nan)
    output[:, 0] = scores[child_index]
    typed = parents >= 0
    output[:, 2:4][typed] = scores[np.searchsorted(needed, parents[typed])]
    if len(siblings):
        values = scores[np.searchsorted(needed, siblings)]
        valid = np.isfinite(values)
        totals = np.bincount(sib_groups[valid], weights=values[valid], minlength=sib_groups.max() + 1)
        counts = np.bincount(sib_groups[valid], minlength=len(totals))
        has_sibling = (groups >= 0) & (counts[groups] > 1)
        group = groups[has_sibling]
        output[has_sibling, 1] = totals[group] / counts[group]
    return output


def compute_robust_scores(weights, pedigree, *, seen=None, **options):
    """Return one chromosome's scores for a single weight vector."""
    return compute_robust_panel([weights], pedigree, seen=[seen], **options)[0]


def compute_robust_panel(panel, pedigree, *, bedfile=None, bgenfile=None, ids=None,
                         parent_origin=None, parent_origin_map=None, chromosome=None,
                         batch_size=None, num_threads=1, phased=True, seen=None):
    """Score observed relatives for all axes using a single origin inference.

    The returned list has one entry per weight vector. An axis with no matched
    markers on this chromosome has no contribution and returns None.
    """
    from snipar.pgs_origin import score_parental_haplotypes

    if seen is None:
        seen = [None] * len(panel)
    if not panel or len(seen) != len(panel):
        raise ValueError("Provide at least one weight vector and one marker record per score")
    results = [None] * len(panel)
    with open_observed(bedfile, bgenfile, num_threads=num_threads) as source:
        aligned = _aligned_panel(source, panel, seen)
        if aligned is None:
            return results
        markers, effects, centers, mass = aligned
        cohort, children, parents, sib_rows, sib_groups, groups = observed_family_rows(pedigree, source.ids, ids, phased)
        if not len(children):
            raise ValueError('No genotyped individuals meet the family requirements for robust PGS')
        has_parent = parents >= 0
        needed = np.unique(np.concatenate((children, parents[has_parent], sib_rows)))
        child_index = np.searchsorted(needed, children)
        # A selected child's unreported siblings still contribute to the common mask.
        members, par, family = family_rows(children, parents, groups, sib_rows, sib_groups)
        oriented = phased and (parent_origin is not None or not source.bed and source.phased)
        sums = np.zeros((len(children), 7, len(panel)))
        use_phase = (par >= 0).any(axis=1) & oriented
        diploid = np.flatnonzero(~use_phase)
        shared, relatives = None, None
        if len(diploid):
            shared = SharedBlock(family, diploid, sums, centers, mass)
            relatives = (np.searchsorted(needed, members[diploid]),
                         np.where(par[diploid] < 0, -1, np.searchsorted(needed, par[diploid])))
        dosage_scores, means = _score_observed(source, needed, child_index, markers, effects,
                                               batch_size, shared, relatives)

        haplotypes = None
        if use_phase.any():
            path = _pattern_path(parent_origin, source, chromosome)
            shared = SharedBlock(family, np.flatnonzero(use_phase), sums, centers, mass)
            with _labeled_haplotypes(path) as labeled:
                haplotypes = score_parental_haplotypes(
                    source, members, par, markers, effects, means, labeled_bgen=labeled,
                    mapfile=parent_origin_map, chromosome_fallback=chromosome,
                    batch_size=batch_size, num_threads=num_threads, shared=shared,
                )[:len(children)]

    columns = ROBUST_SCORE_COLUMNS if phased else DIPLOID_SCORE_COLUMNS
    for axis in np.flatnonzero((effects != 0).any(axis=0)):
        weights = panel[axis]
        output = _family_output(dosage_scores[:, axis], child_index, parents, groups,
                                sib_rows, sib_groups, needed, columns)
        if haplotypes is not None:
            output[:, 4:] = haplotypes[:, :, axis]
        result = pgarray(output, cohort[:, 1], sid=np.asarray(columns), fams=cohort[:, 0],
                         par_status=(parents < 0).astype(np.int8), ped=cohort)
        metric = 'weight' if weights.a1_freq is None else 'loading'
        result.shared = SharedScores(sums[:, :, axis], len(weights.weights), metric, oriented)
        results[axis] = result
    return results
