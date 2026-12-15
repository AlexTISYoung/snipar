"""Chromosome-wide duoHMM labels and random access to an observed parent's transmissions."""

from contextlib import contextmanager, nullcontext
from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from tempfile import TemporaryDirectory, TemporaryFile
from types import SimpleNamespace

import numpy as np
from numba import njit

from snipar.ibd_prephase import read_phased_calls
from snipar.imputation.duohmm import advance_parental_origin, call_parental_origin, recombination_probabilities
from snipar.map import get_map_positions
from snipar.resources import available_cpus, get_memory_budget, plan_batches
from snipar.utilities import open_bgen


def chromosome_names(names):
    def label(name):
        value = name.lower().removeprefix('chr').removesuffix('.0')
        return str(int(value)) if value.isdecimal() else value
    return np.array([label(name) for name in np.asarray(names, dtype=str)])


def iter_origin_blocks(reader, samples, duos, markers, *, mapfile=None, threads=1, batch_size=None,
                       flanking_only=False, chromosome_fallback=None, memory_limit=None):
    """Yield phased calls, origin labels, and target columns/indices in reverse genomic order.

    Duos contain (parent, child) indices into the selected samples. The HMM
    uses every biallelic marker from the supplied reader on each requested
    chromosome, including markers outside the association or scoring panel.
    Source-level quality filters have already been applied.
    """
    chrom = chromosome_names(reader.chromosomes)
    if chromosome_fallback is not None:
        chrom = np.where(chrom == '', str(chromosome_fallback), chrom)
    positions = np.asarray(reader.positions, dtype=np.int64)
    if hasattr(reader, 'nalleles'):
        biallelic = np.asarray(reader.nalleles) == 2
    else:
        biallelic = np.char.count(reader.allele_ids, ',') == 1
    target = np.full(len(positions), -1, dtype=np.intp)
    target[markers] = np.arange(len(markers))
    # Per-marker costs include the BGEN probability planes and hard calls,
    # the two label matrices and a four-state history per active HMM worker.
    threads = min(threads, available_cpus())
    budget = get_memory_budget()
    if memory_limit is not None:
        budget = min(budget, memory_limit)
    boundary_bytes = 128 * len(duos)
    # A legacy decoder can expand an entire source marker in each I/O
    # thread, even when a small subset of samples is selected. Preserve
    # space for the HMM block by reducing the reader concurrency first.
    decode_bytes = max(1, 32 * len(reader.samples))
    decode_threads = min(threads, max(1, (budget - boundary_bytes) // (2 * decode_bytes)))
    source = SimpleNamespace(reader=reader, threads=decode_threads)
    fixed = decode_bytes * decode_threads + boundary_bytes
    per_marker = 20 * len(samples) + 3 * len(duos) + 32 * min(len(duos), threads)

    for chromosome in np.unique(chrom[markers]):
        ordered = np.flatnonzero((chrom == chromosome) & biallelic)
        if not len(ordered):
            continue
        ordered = ordered[np.argsort(positions[ordered], kind='stable')]
        pos = positions[ordered]
        genetic = None
        if mapfile is not None:
            if flanking_only and not chromosome and '@' in str(mapfile):
                raise ValueError('Cannot expand @ in --parent-origin-map for BGEN markers with no chromosome. '
                                 'Supply a single --chr_range, use @ in the BGEN filename pattern, '
                                 'or provide the map filename directly.')
            path = str(mapfile).replace('@', chromosome)
            genetic = get_map_positions(path, SimpleNamespace(pos=pos), min_map_prop=None, extrapolate=True)
            # Extrapolating below the first anchor can give negative cM. Only
            # differences enter the transition probabilities.
            genetic -= min(0., genetic[0])
        recombination = recombination_probabilities(pos, genetic)
        _, width = plan_batches(len(ordered), per_marker, batch_size=batch_size, fixed_bytes=fixed,
                                memory_limit=budget)
        starts = range(0, len(ordered), width)
        state_bytes = len(duos) * 4 * np.dtype(np.float64).itemsize
        with TemporaryFile() as checkpoint:
            alpha = None
            for first in starts[:-1]:
                block = slice(first, first + width)
                phased = read_phased_calls(source, samples, ordered[block])
                alpha = advance_parental_origin(phased, duos, recombination[block], alpha, threads=threads)
                checkpoint.write(memoryview(alpha))
                del phased

            beta = None
            for first in reversed(starts):
                block = slice(first, min(first + width, len(ordered)))
                alpha = None
                if first:
                    checkpoint.seek((first // width - 1) * state_bytes)
                    alpha = np.frombuffer(checkpoint.read(state_bytes), dtype=np.float64).reshape(-1, 4)
                phased = read_phased_calls(source, samples, ordered[block])
                labels, copies, beta = call_parental_origin(phased, duos, recombination[block], alpha, beta,
                                                            threads=threads, flanking_only=flanking_only)
                del copies
                target_rows = target[ordered[block]]
                columns = np.flatnonzero(target_rows >= 0)
                if columns.size:
                    yield phased, labels, columns, target_rows[columns]
                del phased, labels


@njit(cache=True)
def _pack_transmitted(phased, labels, duos, columns, both):
    # A zero code denotes missing (also the default for skipped markers).
    bits = 4 if both else 2
    per_byte = 8 // bits
    packed = np.zeros((len(columns), (len(duos) + per_byte - 1) // per_byte), dtype=np.uint8)
    for i in range(len(duos)):
        parent, child = duos[i]
        shift = bits * (i % per_byte)
        for j, marker in enumerate(columns):
            p0, p1 = phased[parent, marker]
            c0, c1 = phased[child, marker]
            origin = labels[i, marker]
            if origin < 0 or min(p0, p1, c0, c1) < 0:
                continue
            allele = phased[child, marker, origin]
            if allele != p0 and allele != p1:
                continue
            if both:
                allele |= phased[child, marker, 1 - origin] << 1
            packed[j, i // per_byte] |= (1 + allele) << shift
    return packed


@njit(cache=True)
def _unpack_transmitted(data, columns, duos, both, other_parent):
    result = np.empty((len(columns), len(duos)), dtype=np.float32)
    bits = 4 if both else 2
    per_byte = 8 // bits
    mask = (1 << bits) - 1
    for j, column in enumerate(columns):
        for i, duo in enumerate(duos):
            shift = bits * (duo % per_byte)
            code = (data[column, duo // per_byte] >> shift) & mask
            result[j, i] = np.nan if code == 0 else ((code - 1) >> int(other_parent)) & 1
    return result.T


@dataclass(frozen=True)
class DuoTransmissions:
    """Packed observed-parent transmissions, optionally retaining both child alleles."""

    path: Path
    n_duos: int
    n_variants: int
    both: bool = False

    @property
    def stride(self):
        per_byte = 2 if self.both else 4
        return (self.n_duos + per_byte - 1) // per_byte

    def read(self, variant_indices, duo_rows=None, *, other_parent=False):
        """Return first-allele transmission (0, 1 or NaN), duos by raw marker indices."""
        markers = np.asarray(variant_indices, dtype=np.intp)
        if other_parent and not self.both:
            raise ValueError('This transmission table retains only the observed-parent allele')
        duos = np.arange(self.n_duos) if duo_rows is None else np.asarray(duo_rows, dtype=np.intp)
        if markers.ndim != 1 or duos.ndim != 1 or np.any((duos < 0) | (duos >= self.n_duos)):
            raise ValueError('Invalid duo rows or marker indices for transmission read')
        if self.n_variants == 0:
            if markers.size:
                raise ValueError('Variant was not prepared for transmission analysis')
            return np.empty((len(duos), 0), dtype=np.float32)
        index = np.memmap(self.path, mode='r', dtype=np.int64, shape=(self.n_variants,))
        columns = np.searchsorted(index, markers)
        if np.any(columns == len(index)) or np.any(index[columns] != markers):
            raise ValueError('Variant was not prepared for transmission analysis')
        if not len(duos) or not len(markers):
            return np.empty((len(duos), len(markers)), dtype=np.float32)
        data = np.memmap(self.path, mode='r', dtype=np.uint8, offset=index.nbytes,
                         shape=(self.n_variants, self.stride))
        return _unpack_transmitted(data, columns, duos, self.both, other_parent)


@contextmanager
def prepare_duo_transmissions(reader, children, parents, variant_indices, *, mapfile=None,
                              threads=1, batch_size=None, chromosome_fallback=None, both=False, memory_limit=None):
    """Infer the transmitted first allele in observed parent–offspring duos.

    Accept a BGEN filename or an open reader (including converted phased VCF).
    Children, parents, and target markers are raw indices into that reader.
    Both individuals must have two high-confidence (>0.99) haplotype calls.
    All duos require a child haplotype label with posterior probability at
    least 0.99 from the flanking data, and a compatible observed parental
    allele. This avoids selecting on whether the child's genotype at the
    tested marker makes the transmission easy to infer.
    The descriptor can be used in other processes within this context.
    A chromosome fallback fills only missing BGEN chromosome labels.
    Set both=True to store four bits per duo and retain the child's other
    allele on the same called markers for the joint sibling regression.
    """
    source = open_bgen(reader) if isinstance(reader, (str, bytes, PathLike)) else nullcontext(reader)
    with TemporaryDirectory(prefix='snipar-duos-') as directory:
        with source as reader:
            children = np.asarray(children, dtype=np.intp)
            parents = np.asarray(parents, dtype=np.intp)
            raw = np.asarray(variant_indices, dtype=np.intp)
            if raw.ndim != 1 or np.any((raw < 0) | (raw >= len(reader.positions))):
                raise ValueError('Duo marker indices must be valid source rows')
            if children.ndim != 1 or parents.shape != children.shape or np.any(children == parents):
                raise ValueError('Each duo must identify a distinct parent and child')
            samples = np.union1d(parents, children)
            if np.any((samples < 0) | (samples >= len(reader.samples))):
                raise ValueError('Duo sample indices must be valid source rows')
            if threads < 1:
                raise ValueError('threads must be positive')
            duos = np.column_stack((np.searchsorted(samples, parents), np.searchsorted(samples, children)))
            markers = np.unique(raw).astype(np.int64, copy=False)
            table = DuoTransmissions(Path(directory) / 'transmissions.bin', len(duos), len(markers), both)
            stride = table.stride
            with table.path.open('wb') as stream:
                markers.tofile(stream)
                stream.truncate(markers.nbytes + len(markers) * stride)
                if stride and len(markers):
                    for phased, labels, columns, targets in iter_origin_blocks(
                            reader, samples, duos, markers, mapfile=mapfile, threads=threads,
                            batch_size=batch_size, flanking_only=True, chromosome_fallback=chromosome_fallback,
                            memory_limit=memory_limit):
                        packed = _pack_transmitted(phased, labels, duos, columns, both)
                        # Usually all target rows form one contiguous run. An
                        # unsorted source can instead interleave physical positions.
                        first = 0
                        for end in np.append(np.flatnonzero(np.diff(targets) != 1) + 1, len(targets)):
                            stream.seek(markers.nbytes + int(targets[first]) * stride)
                            stream.write(memoryview(packed[first:end]))
                            first = end
                        del phased, labels, packed
        yield table
