"""Sibling segment I/O, marker posteriors and genome-wide relatedness."""
from array import array

from contextlib import contextmanager
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import pandas as pd
import numpy as np

from snipar.ibd_semantics import TRANSMISSIONS
from snipar.utilities import encode_str_array, outfile_name


SEGMENT_HEADER = "ID1\tID2\tIBDType\tChr\tstart_coordinate\tstop_coordinate\tstartSNP\tstopSNP\tlength\n"


def read_segments(segments_path, chromosome, genotype_ids):
    """Load inclusive base-pair intervals for eligible, genotyped siblings."""
    columns = ["ID1", "ID2", "start_coordinate", "stop_coordinate", "IBDType"]
    types = dict.fromkeys(columns[:2] + ["Chr"], str)
    types.update(dict.fromkeys(columns[2:], int))
    ibd = {}
    # The compact native plan keeps only IBD for eligible families. At
    # ingestion, discard segments whose samples are absent entirely.
    chromosome_labels = (str(chromosome), f"{chromosome}.0")
    with pd.read_csv(segments_path, sep=r"\s+", dtype=types,
                     keep_default_na=False, usecols=[*columns, "Chr"], chunksize=200_000) as parts:
        for part in parts:
            selected = part["Chr"].isin(chromosome_labels)
            selected &= part["ID1"].isin(genotype_ids) & part["ID2"].isin(genotype_ids)
            for first, second, start, stop, ibd_type in part.loc[selected, columns].itertuples(
                    index=False, name=None):
                key = (first, second)
                segments = ibd.get(key)
                if segments is None:
                    # Pack coordinates and states while reading the
                    # file so segment RAM does not scale with Python
                    # object overhead for every integer.
                    ibd[key] = segments = array('i')
                segments.extend((start, stop, ibd_type))
    return ibd


def _interval_weights(positions, genetic_map):
    """Trapezoidal weights on the span of the retained markers."""
    steps = np.stack((np.diff(genetic_map), np.diff(positions) / 1e6)) * .5
    weights = np.zeros((2, len(positions)))
    weights[:, :-1] += steps
    weights[:, 1:] += steps
    return weights


class Relatedness:
    """Accumulate cM- and Mb-weighted state lengths in original pair order."""

    def __init__(self, pairs):
        self.pairs = pairs
        self.lengths = np.zeros((len(pairs), 2, 3))
        self.spans = np.zeros((len(pairs), 2))
        self.hbd = None
        self.chromosomes = np.zeros(len(pairs), dtype=np.int32)

    @contextmanager
    def chromosome_batch(self, rows, posterior_prefix=None):
        """Return an inference callback and atomically finish a posterior file."""
        weights = span = output = scratch = target = None
        written = 0

        def store(chrom, pairs, snps, positions, genetic_map, probabilities, pair_indices, *, hbd=None):
            nonlocal weights, span, output, scratch, target, written
            if weights is None:
                weights = _interval_weights(positions, genetic_map)
                span = weights.sum(axis=1)
                if posterior_prefix is not None:
                    target = Path(outfile_name(posterior_prefix, '.ibd.posterior.hdf5', chrom))
                    scratch = TemporaryDirectory(prefix='.snipar-ibd-', dir=target.parent)
                    output = h5py.File(Path(scratch.name) / target.name, 'w')
                    output.attrs.update(format_version=1, chromosome=str(chrom))
                    output['positions'] = np.asarray(positions, dtype=np.int64)
                    output['variant_ids'] = encode_str_array(snps)
                    output['genetic_map_cm'] = genetic_map
                    pair_dtype = encode_str_array(self.pairs[rows]).dtype
                    output.create_dataset('pairs', (0, 2), maxshape=(len(rows), 2), dtype=pair_dtype)
                    output.create_dataset('probabilities', (0, len(positions), 3),
                                          maxshape=(len(rows), len(positions), 3), dtype=np.float32,
                                          chunks=(1, min(len(positions), 1024), 3),
                                          compression='lzf', shuffle=True)
                    output['probabilities'].attrs.update(
                        quantity=TRANSMISSIONS, columns="P(T=0) P(T=1) P(T=2)",
                        definition="T counts parents who transmitted the same physical homolog to both siblings.",
                    )
            selected = rows[pair_indices]
            self.lengths[selected] += np.einsum('pmk,dm->pdk', probabilities, weights, dtype=np.float64)
            if hbd is not None:
                if self.hbd is None:
                    self.hbd = np.zeros_like(self.lengths)
                # A match of physical homologs implies a match of ancestral
                # copies. The converse fails, even when neither child is autozygous.
                for p, share in zip(probabilities, hbd.sharing):
                    if np.any(share[:, 2] + 1.e-6 < .5 * p[:, 1] + p[:, 2]):
                        raise ValueError("Ancestral sibling R cannot be smaller than E[T]/2")
                self.hbd[selected] += np.einsum('pmk,dm->pdk', hbd.sharing, weights, dtype=np.float64)
            self.spans[selected] += span
            self.chromosomes[selected] += 1
            if output is not None:
                stop = written + len(pairs)
                output['pairs'].resize(stop, axis=0)
                output['pairs'][written:stop] = encode_str_array(pairs)
                output['probabilities'].resize(stop, axis=0)
                output['probabilities'][written:stop] = probabilities
                if hbd is not None:
                    hbd.write(output, written)
                written = stop

        # Pair summaries require marginal probabilities, but only the
        # posterior archive needs observed genotype checks and dosages.
        store.retain_family_evidence = posterior_prefix is not None
        try:
            yield store
            if output is not None:
                output.close()
                (Path(scratch.name) / target.name).replace(target)
        finally:
            if output is not None:
                output.close()
            if scratch is not None:
                scratch.cleanup()

    def write(self, prefix):
        target = Path(str(prefix).replace('@', 'genome') + '.ibd.relatedness.tsv.gz')
        with TemporaryDirectory(prefix='.snipar-ibd-', dir=target.parent) as directory:
            pending = Path(directory) / target.name
            with gzip.open(pending, 'wt', compresslevel=3, encoding='utf-8') as output:
                columns = ('ID1', 'ID2', 'N_CHR', 'Span_cM', 'IBD0_cM', 'IBD1_cM', 'IBD2_cM',
                           'PropIBD_cM', 'Span_Mb', 'IBD0_Mb', 'IBD1_Mb', 'IBD2_Mb', 'PropIBD_Mb')
                if self.hbd is not None:
                    columns += tuple(f'{key}_{unit}' for unit in ('cM', 'Mb') for key in ('F1', 'F2', 'R', 'D'))
                output.write('\t'.join(columns) + '\n')
                for row in np.flatnonzero(self.chromosomes):
                    values = []
                    for lengths, span in zip(self.lengths[row], self.spans[row]):
                        share = (.5 * lengths[1] + lengths[2]) / span if span > 0 else np.nan
                        values.extend(f'{value:.10g}' for value in (span, *lengths, share))
                    if self.hbd is not None:
                        for sums, span in zip(self.hbd[row], self.spans[row]):
                            x, y, r = sums / span if span > 0 else (np.nan, np.nan, np.nan)
                            values.extend(f'{v:.10g}' for v in (x,y,r,r-.5*(x+y)))
                    output.write('\t'.join((*self.pairs[row], str(self.chromosomes[row]), *values)) + '\n')
            pending.replace(target)
        if self.hbd is not None:
            print("PropIBD is the fraction of parental homologs shared by transmission. "
                  "R includes all ancestral matches. For GRDR use sibling-hbd with the marker posteriors.")
        return target
