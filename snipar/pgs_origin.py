"""Score paternal and maternal offspring haplotypes in a common allele frame."""

import gzip
from pathlib import Path
from struct import unpack
from tempfile import TemporaryFile
from types import SimpleNamespace

import numpy as np
from numba import njit

from snipar.ibd_prephase import read_phased_calls
from snipar.imputation.duohmm import (
    advance_parental_origin, call_parental_origin, recombination_probabilities,
)
from snipar.imputation.origin_export import _HEADER_DATA
from snipar.map import get_map_positions
from snipar.read.family import IdIndex
from snipar.read.variants import bgen_variant_ids
from snipar.resources import plan_batches


def validate_paternal_maternal_input(path):
    """Require the paternal|maternal order declaration written by family.py."""
    path = Path(path)
    if path.name.endswith(('.vcf', '.vcf.gz')):
        opener = gzip.open if path.suffix == '.gz' else open
        key = b'##SNIPar_haplotype_order='
        with opener(path, 'rb') as file:
            declared = set()
            for line in file:
                if not line.startswith(b'##'):
                    break
                if line.startswith(key):
                    declared.add(line[len(key):].strip())
        if declared == {b'paternal|maternal'}:
            return
    elif path.suffix == '.bgen':
        with path.open('rb') as file:
            header = file.read(20)
            if (len(header) == 20 and header[16:20] == b'bgen'
                    and unpack('<I', header[4:8])[0] == 20 + len(_HEADER_DATA)
                    and file.read(len(_HEADER_DATA)) == _HEADER_DATA):
                return
    raise ValueError(f'{path} must declare paternal|maternal haplotypes as exported by family.py')


def _chromosomes(names):
    return np.array([name.lower().removeprefix('chr').removesuffix('.0')
                     for name in np.asarray(names, dtype=str)])


@njit(cache=True)
def _add_inferred_scores(haplotypes, labels, local_children, child_duos, duos, score_columns,
                         weights, means, result, called):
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
            center = means[j] / 2
            result[i, 0] += (a - center) * weights[j]
            result[i, 1] += (b - center) * weights[j]
            called[i] = True


def _score_inferred(source, children, parents, markers, weights, means, mapfile, batch_size, threads,
                    result, called):
    parent_children, roles = np.nonzero(parents >= 0)
    parent_samples = parents[parent_children, roles]
    samples = np.union1d(children, parent_samples).astype(np.intp, copy=False)
    local_children = np.searchsorted(samples, children)
    duos = np.column_stack((np.searchsorted(samples, parent_samples), local_children[parent_children]))
    child_duos = np.full(parents.shape, -1, dtype=np.intp)
    child_duos[parent_children, roles] = np.arange(len(duos))

    reader = source.reader
    phase_source = SimpleNamespace(reader=reader, threads=threads)
    chrom = _chromosomes(reader.chromosomes)
    positions = np.asarray(reader.positions, dtype=np.int64)
    if hasattr(reader, 'nalleles'):
        biallelic = np.asarray(reader.nalleles) == 2
    else:
        biallelic = np.char.count(reader.allele_ids, ',') == 1
    weighted = np.full(len(positions), -1, dtype=np.intp)
    weighted[markers] = np.arange(len(markers))
    fixed_bytes = source.fixed_bytes + 128 * len(duos)
    per_marker = 20 * len(samples) + 2 * len(duos) + 32 * min(len(duos), threads)

    for chromosome in np.unique(chrom[markers]):
        ordered = np.flatnonzero((chrom == chromosome) & biallelic)
        ordered = ordered[np.argsort(positions[ordered], kind='stable')]
        if not len(ordered):
            continue
        score_rows = weighted[ordered]
        pos = positions[ordered]
        genetic = None
        if mapfile is not None:
            path = str(mapfile).replace('@', chromosome)
            genetic = get_map_positions(path, SimpleNamespace(pos=pos), min_map_prop=None, extrapolate=True)
        recombination = recombination_probabilities(pos, genetic)
        _, width = plan_batches(len(ordered), per_marker, batch_size=batch_size, fixed_bytes=fixed_bytes)
        starts = range(0, len(ordered), width)
        state_bytes = len(duos) * 4 * np.dtype(np.float64).itemsize
        with TemporaryFile() as checkpoint:
            alpha = None
            for first in starts[:-1]:
                block = slice(first, first + width)
                haplotypes = read_phased_calls(phase_source, samples, ordered[block])
                alpha = advance_parental_origin(haplotypes, duos, recombination[block], alpha, threads=threads)
                checkpoint.write(alpha.tobytes())
                del haplotypes

            beta = None
            for first in reversed(starts):
                block = slice(first, min(first + width, len(ordered)))
                alpha = None
                if first:
                    checkpoint.seek((first // width - 1) * state_bytes)
                    alpha = np.frombuffer(checkpoint.read(state_bytes), dtype=np.float64).reshape(-1, 4)
                haplotypes = read_phased_calls(phase_source, samples, ordered[block])
                labels, copies, beta = call_parental_origin(haplotypes, duos, recombination[block], alpha, beta,
                                                            threads=threads)
                del copies
                columns = np.flatnonzero(score_rows[block] >= 0)[::-1]
                score = score_rows[first + columns]
                _add_inferred_scores(haplotypes, labels, local_children, child_duos, duos, columns,
                                     weights[score], means[score], result, called)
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
    chromosomes = _chromosomes(chrom)
    keys = list(zip(chromosomes, pos, source.sid[markers]))
    aliases = [None if value in ('', '.') else (chrom, coord, value)
               for chrom, coord, value in zip(chromosomes, pos, alias)]
    requested = set(keys) | (set(aliases) - {None})
    by_key = {}
    for i, key in enumerate(zip(_chromosomes(labeled.chromosomes), labeled.positions, label_ids)):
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
def _add_labeled_scores(haplotypes, dosage, rows, children, parents, flip, weights, means, result, called):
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
            center = means[j] / 2
            result[index, 0] += (a - center) * weights[j]
            result[index, 1] += (b - center) * weights[j]
            called[index] = True


def _score_labeled(source, children, parents, markers, weights, means, labeled, batch_size, threads, result, called):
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
    _, width = plan_batches(len(score), 20 * len(found) + 20 * len(samples), batch_size=batch_size,
                            fixed_bytes=source.fixed_bytes + 32 * len(labeled.samples) * threads)
    for first in range(0, len(score), width):
        block = slice(first, first + width)
        selected = score[block]
        haplotypes = read_phased_calls(label_source, rows[found], label_markers[block])
        dosage = source.read(samples, markers[selected], require_calls=True)
        _add_labeled_scores(haplotypes, dosage, found, local_children, local_parents, flip[block],
                            weights[selected], means[selected], result, called)


def score_parental_haplotypes(source, child_rows, parent_rows, markers, weights, means, *,
                               labeled_bgen=None, mapfile=None, batch_size=None, num_threads=1):
    """Return centered paternal and maternal haplotype scores for observed children.

    ``source`` is an open observed genotype source. Child and parent rows
    refer to that source, with the father before the mother and -1 for an
    absent parent. Markers, first-allele weights and diploid dosage centers
    correspond to the ordinary PGS. An open ``labeled_bgen`` uses the checked
    paternal|maternal order from family.py, including VCF converted to BGEN.
    Children without a genotyped parent or a usable transmission score
    receive NaN in both columns. Unresolved calls contribute neither allele.
    """
    child_rows = np.asarray(child_rows, dtype=np.intp)
    parent_rows = np.asarray(parent_rows, dtype=np.intp)
    markers = np.asarray(markers, dtype=np.intp)
    weights = np.asarray(weights, dtype=np.float64)
    means = np.asarray(means, dtype=np.float64)
    if child_rows.ndim != 1 or parent_rows.shape != (len(child_rows), 2):
        raise ValueError('Child and parent genotype rows are not aligned')
    if markers.ndim != 1 or weights.shape != markers.shape or means.shape != markers.shape:
        raise ValueError('PGS markers, weights and dosage centers are not aligned')
    if (np.any((child_rows < -1) | (child_rows >= len(source.ids)))
            or np.any((parent_rows < -1) | (parent_rows >= len(source.ids)))
            or np.any((markers < 0) | (markers >= len(source.sid)))
            or np.any((child_rows[:, None] == parent_rows) & (parent_rows >= 0))
            or np.any((parent_rows[:, 0] == parent_rows[:, 1]) & (parent_rows[:, 0] >= 0))):
        raise ValueError('PGS sample or marker rows are outside the observed genotype design')
    eligible = np.flatnonzero(np.any(parent_rows >= 0, axis=1) & (child_rows >= 0))
    result = np.full((len(child_rows), 2), np.nan)
    valid = np.isfinite(means) & np.isfinite(weights) & (weights != 0)
    if not len(eligible) or not valid.any():
        return result
    markers, weights, means = markers[valid], weights[valid], means[valid]
    scores = np.zeros((len(eligible), 2))
    called = np.zeros(len(eligible), dtype=bool)
    if labeled_bgen is not None:
        _score_labeled(source, child_rows[eligible], parent_rows[eligible], markers, weights, means,
                       labeled_bgen, batch_size, num_threads, scores, called)
    elif not source.bed and source.phased:
        _score_inferred(source, child_rows[eligible], parent_rows[eligible], markers, weights, means, mapfile,
                        batch_size, num_threads, scores, called)
    result[eligible[called]] = scores[called]
    return result
