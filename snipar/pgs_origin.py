"""Score paternal and maternal offspring haplotypes in a common allele frame."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
from numba import njit

from snipar.ibd_prephase import read_phased_calls
from snipar.imputation.duo_transmit import chromosome_names, iter_origin_blocks
from snipar import vcf
from snipar.read import bgen
from snipar.read.family import IdIndex
from snipar.read.variants import bgen_variant_ids
from snipar.resources import plan_batches


def validate_paternal_maternal_input(path):
    """Require the paternal|maternal order declaration written by family.py."""
    path = Path(path)
    if path.name.endswith(('.vcf', '.vcf.gz', '.vcf.bgz', '.vcf.bgzf')) and vcf.paternal_first(path):
        return
    if path.suffix == '.bgen' and bgen.paternal_first(path):
        return
    raise ValueError(f'{path} must declare paternal|maternal haplotypes as exported by family.py')


@njit(cache=True, inline='always')
def _add_transmission(a, b, i, j, weights, means, result, called, paternal):
    """Use a single oriented allele pair to update every applicable score."""
    if paternal.size:
        paternal[i, j] = a
    center = means[j] / 2
    for axis in range(weights.shape[1]):
        w = weights[j, axis]
        if w != 0:
            result[i, 0, axis] += (a - center) * w
            result[i, 1, axis] += (b - center) * w
            called[i, axis] = True


@njit(cache=True)
def _add_inferred_scores(haplotypes, labels, local_children, child_duos, duos, score_columns,
                         weights, means, result, called, paternal):
    for i in range(len(local_children)):
        father, mother = child_duos[i]
        child = local_children[i]
        for j in range(len(score_columns)):
            marker = score_columns[j]
            a, b = haplotypes[child, marker]
            if a < 0 or b < 0:
                continue
            if a != b:
                p = labels[father, marker] if father >= 0 else -1
                m = labels[mother, marker] if mother >= 0 else -1
                if (p >= 0 and p == m) or (p < 0 and m < 0):
                    continue
                if p == 1 or (p < 0 and m == 0):
                    a, b = b, a
            if father >= 0:
                p1, p2 = haplotypes[duos[father, 0], marker]
                if p1 == p2 and p1 >= 0 and p1 != a:
                    continue
            if mother >= 0:
                m1, m2 = haplotypes[duos[mother, 0], marker]
                if m1 == m2 and m1 >= 0 and m1 != b:
                    continue
            _add_transmission(a, b, i, j, weights, means, result, called, paternal)


def _paternal_block(shared, rows, width):
    # Reuse the exact origin decisions made for the ordinary PGS. No second HMM.
    if shared is None:
        return np.empty((0, 0), dtype=np.int8)
    return np.full((rows, width), -1, dtype=np.int8)


def _score_inferred(source, children, parents, markers, weights, means, mapfile, batch_size, threads,
                    result, called, chromosome_fallback, shared):
    parent_children, roles = np.nonzero(parents >= 0)
    parent_samples = parents[parent_children, roles]
    samples = np.union1d(children, parent_samples).astype(np.intp, copy=False)
    local_children = np.searchsorted(samples, children)
    local_parents = np.where(parents >= 0, np.searchsorted(samples, parents), -1)
    duos = np.column_stack((np.searchsorted(samples, parent_samples), local_children[parent_children]))
    child_duos = np.full(parents.shape, -1, dtype=np.intp)
    child_duos[parent_children, roles] = np.arange(len(duos))

    for haplotypes, labels, columns, score in iter_origin_blocks(
            source.reader, samples, duos, markers, mapfile=mapfile, batch_size=batch_size, threads=threads,
            chromosome_fallback=chromosome_fallback,
            extra_bytes_per_marker=(len(children) if shared is not None else 0) + 40 * weights.shape[1]):
        # Accumulate from right to left as in the backward pass, preserving
        # floating point addition order across different batch sizes.
        columns, score = columns[::-1], score[::-1]
        paternal = _paternal_block(shared, len(children), len(score))
        _add_inferred_scores(haplotypes, labels, local_children, child_duos, duos, columns,
                             weights[score], means[score], result, called, paternal)
        if shared is not None:
            shared.add(haplotypes, columns, local_children, local_parents, paternal,
                       weights[score], means[score], score)
        del paternal
        del haplotypes, labels


def _alleles(reader, markers):
    pairs = (reader.read_allele_ids(markers) if hasattr(reader, 'read_allele_ids')
             else reader.allele_ids[markers])
    return np.array([pair.split(',') for pair in pairs]).T


def _label_variants(source, markers, labeled):
    reader = source.reader
    if source.bed:
        chrom, pos = reader.chromosome[markers], reader.bp_position[markers]
        first, second = reader.allele_1[markers], reader.allele_2[markers]
        alias = np.full(len(markers), '')
    else:
        chrom, pos = reader.chromosomes[markers], reader.positions[markers]
        first, second = _alleles(reader, markers)
        # family.py uses rsID when available, even if scoring selected SNPID.
        alias = reader.rsids[markers]
    label_ids, _ = bgen_variant_ids(labeled)
    chromosomes = chromosome_names(chrom)
    keys = list(zip(chromosomes, pos, source.sid[markers]))
    aliases = [None if value in ('', '.') else (chrom, coord, value)
               for chrom, coord, value in zip(chromosomes, pos, alias)]
    requested = set(keys) | (set(aliases) - {None})
    by_key = {}
    for i, key in enumerate(zip(chromosome_names(labeled.chromosomes), labeled.positions, label_ids)):
        if key in requested:
            if key in by_key:
                raise ValueError(f'Duplicate variant {key[2]!r} in parent-of-origin genotypes')
            by_key[key] = i
    index = np.full(len(markers), -1, dtype=np.intp)
    for i, (key, alias) in enumerate(zip(keys, aliases)):
        direct, alternate = by_key.get(key, -1), by_key.get(alias, -1)
        if direct >= 0 and alternate >= 0 and direct != alternate:
            raise ValueError(f'SNP ID and rsID match different parent-of-origin variants for {key[2]!r}')
        index[i] = direct if direct >= 0 else alternate
    comparable = np.flatnonzero(index >= 0)
    if not len(comparable):
        return comparable, index[comparable], np.zeros(0, dtype=bool)
    label_first, label_second = _alleles(labeled, index[comparable])
    same = (first[comparable] == label_first) & (second[comparable] == label_second)
    reverse = (first[comparable] == label_second) & (second[comparable] == label_first)
    if len(np.unique(index[comparable])) != len(comparable):
        raise ValueError('Multiple observed variants match one parent-of-origin variant')
    if not np.all(same | reverse):
        raise ValueError('Parent-of-origin alleles disagree with the observed genotype input')
    return comparable, index[comparable], ~same


@njit(cache=True)
def _add_labeled_scores(haplotypes, dosage, rows, children, parents, flip, weights, means, result, called, paternal):
    for i, index in enumerate(rows):
        child = children[i]
        father, mother = parents[i]
        for j in range(len(weights)):
            a, b = haplotypes[i, j]
            observed = dosage[child, j]
            if a < 0 or b < 0 or observed < 0 or not np.isfinite(observed):
                continue
            if flip[j]:
                a, b = 1 - a, 1 - b
            if a + b != observed:
                raise ValueError('Parent-of-origin dosage disagrees with the observed genotype input')
            if father >= 0:
                p = dosage[father, j]
                if (p == 0 and a == 1) or (p == 2 and a == 0):
                    continue
            if mother >= 0:
                m = dosage[mother, j]
                if (m == 0 and b == 1) or (m == 2 and b == 0):
                    continue
            _add_transmission(a, b, index, j, weights, means, result, called, paternal)


def _score_labeled(source, children, parents, markers, weights, means, labeled, batch_size, threads, result, called, shared):
    rows = IdIndex(labeled.samples).lookup(source.ids[children])
    found = np.flatnonzero(rows >= 0)
    if not found.size:
        return
    score, label_markers, flip = _label_variants(source, markers, labeled)
    if not score.size:
        return
    raw_parents = parents[found]
    samples = np.union1d(children[found], raw_parents[raw_parents >= 0]).astype(np.intp, copy=False)
    local_children = np.searchsorted(samples, children[found])
    local_parents = np.where(raw_parents >= 0, np.searchsorted(samples, raw_parents), -1)
    label_source = SimpleNamespace(reader=labeled, threads=threads)
    if shared is not None:
        aligned_children = np.full(len(children), -1, dtype=np.intp)
        aligned_parents = np.full_like(parents, -1)
        aligned_children[found], aligned_parents[found] = local_children, local_parents
    per_marker = 20 * len(found) + 20 * len(samples) + (len(children) if shared is not None else 0)
    _, width = plan_batches(len(score), per_marker + 40 * weights.shape[1], batch_size=batch_size,
                            fixed_bytes=source.fixed_bytes + 32 * len(labeled.samples) * threads)
    for first in range(0, len(score), width):
        block = slice(first, first + width)
        selected = score[block]
        haplotypes = read_phased_calls(label_source, rows[found], label_markers[block])
        dosage = source.read(samples, markers[selected], require_calls=True)
        paternal = _paternal_block(shared, len(children), len(selected))
        _add_labeled_scores(haplotypes, dosage, found, local_children, local_parents, flip[block],
                            weights[selected], means[selected], result, called, paternal)
        if shared is not None:
            shared.add(dosage, np.arange(len(selected)), aligned_children, aligned_parents, paternal,
                       weights[selected], means[selected], selected)
        del paternal


def score_parental_haplotypes(source, child_rows, parent_rows, markers, weights, means, *,
                               labeled_bgen=None, mapfile=None, batch_size=None, num_threads=1,
                               chromosome_fallback=None, shared=None):
    """Return centered paternal and maternal haplotype scores for observed children.

    ``source`` is an open observed genotype source. Child and parent rows
    refer to that source, with the father before the mother and -1 for an
    absent parent. Markers, first-allele weights and diploid dosage centers
    correspond to the ordinary PGS. An open ``labeled_bgen`` uses the checked
    paternal|maternal order from family.py, including VCF converted to BGEN.
    Children without a genotyped parent or a usable transmission score
    receive NaN in both columns. Unresolved calls contribute neither allele.
    A marker-by-score weight matrix returns (children, 2, scores). A weight
    vector retains the original (children, 2) return shape.
    """
    child_rows = np.asarray(child_rows, dtype=np.intp)
    parent_rows = np.asarray(parent_rows, dtype=np.intp)
    markers = np.asarray(markers, dtype=np.intp)
    weights = np.asarray(weights, dtype=np.float64)
    means = np.asarray(means, dtype=np.float64)
    if child_rows.ndim != 1 or parent_rows.shape != (len(child_rows), 2):
        raise ValueError('Child and parent genotype rows are not aligned')
    scalar = weights.ndim == 1
    if scalar:
        weights = weights[:, None]
    if (markers.ndim != 1 or weights.ndim != 2 or weights.shape[0] != len(markers)
            or not weights.shape[1] or means.shape != markers.shape):
        raise ValueError('PGS markers, weights and dosage centers are not aligned')
    if (np.any((child_rows < -1) | (child_rows >= len(source.ids)))
            or np.any((parent_rows < -1) | (parent_rows >= len(source.ids)))
            or np.any((markers < 0) | (markers >= len(source.sid)))
            or np.any((child_rows[:, None] == parent_rows) & (parent_rows >= 0))
            or np.any((parent_rows[:, 0] == parent_rows[:, 1]) & (parent_rows[:, 0] >= 0))):
        raise ValueError('PGS sample or marker rows are outside the observed genotype design')
    eligible = np.flatnonzero(np.any(parent_rows >= 0, axis=1) & (child_rows >= 0))
    axes = weights.shape[1]
    result = np.full((len(child_rows), 2, axes), np.nan)
    if not np.isfinite(weights).all():
        weights = np.where(np.isfinite(weights), weights, 0.)
    valid = np.isfinite(means) & np.any(weights != 0, axis=1)
    if not len(eligible) or not valid.any():
        return result[:, :, 0] if scalar else result
    if shared is not None:
        if not np.array_equal(eligible, shared.target):
            raise ValueError("Shared PGS rows disagree with observed transmissions")
    if not valid.all():
        if shared is not None:
            shared.mass = shared.mass[valid]
            shared.centers = shared.centers[valid]
        markers, weights, means = markers[valid], weights[valid], means[valid]
    scores = np.zeros((len(eligible), 2, axes))
    called = np.zeros((len(eligible), axes), dtype=bool)
    if labeled_bgen is not None:
        _score_labeled(source, child_rows[eligible], parent_rows[eligible], markers, weights, means,
                       labeled_bgen, batch_size, num_threads, scores, called, shared)
    elif not source.bed and source.phased:
        _score_inferred(source, child_rows[eligible], parent_rows[eligible], markers, weights, means, mapfile,
                        batch_size, num_threads, scores, called, chromosome_fallback, shared)
    for side in range(2):
        scores[:, side, :][~called] = np.nan
    result[eligible] = scores
    return result[:, :, 0] if scalar else result
