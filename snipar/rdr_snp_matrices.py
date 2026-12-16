"""Direct SNP relationships and observed family segregation, streamed by marker.

Every matrix in a bin is divided by that bin's number of retained SNPs. The
dosage kernel K and segregation kernel Q use the same allele and 2p(1-p)
standardization. Rows include all eligible *genotyped* children. No phenotype
is used to select family members, determine parental origin, or compute a
sibling reference mean. Phenotype rosters can be aligned at fit time.
"""
import argparse
from bisect import bisect_right
from contextlib import closing, contextmanager, ExitStack
from collections import Counter, defaultdict, deque
import gzip
import itertools
import json
import math
import os
from pathlib import Path
import re
import sqlite3
import sys
import tempfile

import numpy as np

from snipar import rdr_inputs
from snipar.markers import AUTOSOMES, SNPBlock
from snipar.map import GeneticMap, add_map_argument
from .rdr_snp_build import Accumulator
from .rdr_snp_bundle import write_roster
from .rdr_snp_qc import TransmissionQC
from .rdr_snp_duo import align_frequency, heterozygosity_adjustment, oriented_frequency

from snipar.rdr_ibd import Intervals, mask_and_origins
from snipar.tables import MISSING, records, table_rows

PED_FIELDS = rdr_inputs.PED_FIELDS
DEFAULT_LD_SAMPLE_SIZE = 20_000


def _ped_rows(pedigree):
    source = rdr_inputs.pedigree_rows(pedigree) if isinstance(pedigree, (str, os.PathLike)) else pedigree
    result = []
    homes = {}
    children = set()
    for raw in source:
        r = {k: str(raw[k]) for k in PED_FIELDS}
        f, k, m, d, b = (r[key] for key in PED_FIELDS)
        parents = [v for v in (m, d) if v not in MISSING]
        if (
            f in MISSING
            or b in MISSING
            or k in MISSING
            or k in children
            or k in parents
            or len(parents) != len(set(parents))
            or homes.setdefault(f, (m, d, b)) != (m, d, b)
        ):
            raise ValueError(
                "duplicate child or inconsistent nuclear-family, parent or pedigree-block IDs"
            )
        children.add(k)
        result.append(r)
    if not result:
        raise ValueError("Empty pedigree")
    return result


def excluded_family_pairs(pedigree):
    """Between-home exclusions for shared nuclear members or direct ancestry.

    Use same-family exclusion separately for between-family equations. Sharing
    an extended-pedigree jackknife block alone does not exclude a pair.
    """
    by_id = {}
    owners = defaultdict(set)
    for row in _ped_rows(pedigree):
        f, k, m, d = (row[v] for v in PED_FIELDS[:4])
        parents = [v for v in (m, d) if v not in MISSING]
        by_id[k] = (f, parents)
        for v in (k, *parents):
            owners[v].add(f)
    bad = set()
    for families in owners.values():
        bad.update(itertools.combinations(sorted(families), 2))
    ancestors = {}

    def trace(k, visiting):
        if k not in by_id:
            return set()
        if k in visiting:
            raise ValueError("pedigree contains a directed cycle")
        if k not in ancestors:
            parents = by_id[k][1]
            acc = set(parents)
            for p in parents:
                acc.update(trace(p, visiting | {k}))
            ancestors[k] = acc
        return ancestors[k]

    for k, (f, _) in by_id.items():
        for p in trace(k, set()):
            if p in by_id and by_id[p][0] != f:
                bad.add(tuple(sorted((f, by_id[p][0]))))
    return sorted(bad)


class FamilyRoster:
    """Map observed genotype columns to offspring and shared family references."""

    def __init__(self, samples, pedigree, genotyped=None):
        self.samples = np.asarray(samples, dtype=str)
        if (
            self.samples.ndim != 1
            or not len(self.samples)
            or len(set(self.samples)) != len(self.samples)
        ):
            raise ValueError("Genotype sample IDs must be a nonempty unique vector")
        cols = {v: i for i, v in enumerate(self.samples)}
        typed = set(cols) if genotyped is None else set(map(str, genotyped))
        if not typed <= cols.keys():
            raise ValueError("Genotyped roster contains absent samples")
        self.rows = _ped_rows(pedigree)
        self.exclusions = excluded_family_pairs(self.rows)
        block_for_family = {row["family_id"]: row["block_id"] for row in self.rows}
        self.dependency_block_conflicts = sum(
            block_for_family[left] != block_for_family[right] for left, right in self.exclusions
        )
        groups = defaultdict(list)
        for r in self.rows:
            if r["child_id"] in typed:
                groups[r["family_id"]].append(r)
        children = []
        family = []
        blocks = []
        sizes = []
        typed_parent_counts = []
        parent_cols = []
        self.one_parent_child_parent_ids = []
        for f, items in sorted(groups.items()):
            items = sorted(items, key=lambda x: x["child_id"])
            p = [
                items[0][k]
                for k in ("mother_id", "father_id")
                if items[0][k] in typed and items[0][k] not in MISSING
            ]
            if len(items) == 1 and not p:
                continue
            kids = [r["child_id"] for r in items]
            if len(p) == 1:
                self.one_parent_child_parent_ids.extend((k, p[0]) for k in kids)
            children.extend(kids)
            family.extend([f] * len(items))
            blocks.extend([items[0]["block_id"]] * len(items))
            typed_parent_counts.append(len(p))
            sizes.append(len(items))
            parent_cols.append(([cols[v] for v in p] + [0, 0])[:2])
        if not children:
            raise ValueError("No genotyped offspring with an observed parent or full sibling")
        self.ids = np.asarray(children)
        self.family = np.asarray(family)
        self.block = np.asarray(blocks)
        self.child_columns = np.asarray([cols[k] for k in children])
        self.family_sizes = np.asarray(sizes)
        self.typed_parent_counts = np.asarray(typed_parent_counts)
        self.parent_columns = np.asarray(parent_cols)
        self.family_for_child = np.repeat(np.arange(len(typed_parent_counts)), self.family_sizes)
        self.family_starts = np.r_[0, np.cumsum(self.family_sizes)[:-1]]
        self.one_parent_families = np.flatnonzero(self.typed_parent_counts == 1)
        self.one_parent_children = np.flatnonzero(
            self.typed_parent_counts[self.family_for_child] == 1
        )
        self.one_parent_sizes = self.family_sizes[self.one_parent_families]
        self.one_parent_starts = np.r_[0, np.cumsum(self.one_parent_sizes)[:-1]]
        self.one_parent_family_for_child = np.repeat(
            np.arange(len(self.one_parent_families)), self.one_parent_sizes
        )


class OriginCalls:
    """Native half-open parental-origin intervals, in base pairs or centimorgans."""

    def __init__(self, path):
        header = next(table_rows(path))
        self.unit = "bp" if "start_bp" in header else "cm"
        lo, hi = "start_" + self.unit, "end_" + self.unit
        groups = defaultdict(list)
        for r in records(path, ["child_id", "parent_id", "chrom", lo, hi, "hap"]):
            a, b, h = float(r[lo]), float(r[hi]), int(r["hap"])
            if not (np.isfinite(a) and np.isfinite(b) and a < b and h in (0, 1)):
                raise ValueError("invalid parental-origin interval or copy index")
            groups[(str(r["chrom"]).removeprefix("chr"), r["child_id"], r["parent_id"])].append(
                (a, b, h)
            )
        self.intervals = {}
        for k, v in groups.items():
            parts = np.asarray(Intervals(v).ranges)
            self.intervals[k] = (parts[:, 0], parts[:, 1], parts[:, 2].astype(np.int8))

    def sides(self, roster, chrom, coord):
        out = np.full((len(chrom), len(roster.one_parent_children)), -1, np.int8)
        for c in np.unique(chrom):
            at = np.flatnonzero(chrom == c)
            x = coord[at]
            for j, (child, parent) in enumerate(roster.one_parent_child_parent_ids):
                vals = self.intervals.get((str(c).removeprefix("chr"), child, parent))
                if vals is None:
                    continue
                lo, hi, h = vals
                k = np.searchsorted(hi, x, side="right")
                keep = k < len(hi)
                ii = np.flatnonzero(keep)
                ii = ii[x[ii] >= lo[k[ii]]]
                out[at[ii], j] = h[k[ii]]
        return out


def _dosages(values):
    d = np.asarray(values)
    if d.ndim != 2 or not np.issubdtype(d.dtype, np.number):
        raise ValueError("expected numeric marker-by-sample dosages")
    ok = (d == 0) | (d == 1) | (d == 2)
    if np.any(~ok & (d != -1) & ~np.isnan(d)):
        raise ValueError("expected direct hard calls 0, 1, 2 or missing")
    return np.where(ok, d, -1).astype(np.int8, copy=False)


def _features(dosages, frequencies, roster, typed_copies, weight_freq=None, *,
              het_frequency=None, het_qc=None, copy_tracks=None, chrom=None, cm=None,
              deviations_only=False):
    """Return standardized X/Z marker rows and supported duo-family-locus count."""
    offspring_dosage = dosages[:, roster.child_columns]
    called = offspring_dosage >= 0
    z = offspring_dosage.astype(np.float32)
    # Zero the entire nuclear-family segregation contribution if any sibling
    # reference is missing. Missing dosage in K contributes zero after centering.
    complete = np.logical_and.reduceat(called, roster.family_starts, axis=1)
    z -= (np.add.reduceat(z, roster.family_starts, axis=1) / roster.family_sizes).astype(
        np.float32
    )[:, roster.family_for_child]
    two_parent_families = np.flatnonzero(roster.typed_parent_counts == 2)
    if len(two_parent_families):
        parent0 = dosages[:, roster.parent_columns[two_parent_families, 0]]
        parent1 = dosages[:, roster.parent_columns[two_parent_families, 1]]
        complete[:, two_parent_families] &= (parent0 >= 0) & (parent1 >= 0)
        two_parent_children = np.flatnonzero(
            roster.typed_parent_counts[roster.family_for_child] == 2
        )
        two_parent_family_for_child = np.repeat(
            np.arange(len(two_parent_families)), roster.family_sizes[two_parent_families]
        )
        z[:, two_parent_children] = (
            offspring_dosage[:, two_parent_children]
            - 0.5 * (parent0 + parent1)[:, two_parent_family_for_child]
        )
    # Use a prespecified set of markers for every one-parent family. Choosing
    # the score after observing a child's phase or genotype can spoil centering.
    use_het = None
    if het_frequency is not None:
        if np.shape(het_frequency) != (len(dosages),):
            raise ValueError("Expected one external frequency per variant")
        use_het = np.isfinite(het_frequency)
        if use_het.any() and len(roster.one_parent_families):
            parent = dosages[np.ix_(use_het, roster.parent_columns[roster.one_parent_families, 0])]
            children = offspring_dosage[np.ix_(use_het, roster.one_parent_children)]
            correction, informative = heterozygosity_adjustment(
                children, parent, roster.one_parent_starts, roster.one_parent_sizes,
                np.asarray(het_frequency)[use_het])
            z[np.ix_(use_het, roster.one_parent_children)] += correction[:, roster.one_parent_family_for_child]
            if het_qc is not None:
                het_qc["eligible_heterozygous_parent_loci"] += informative
                het_qc["nonzero_heterozygosity_corrections"] += int(np.count_nonzero(correction))
    supported = 0
    usable = None
    if len(roster.one_parent_families) and typed_copies is not None:
        usable = np.logical_and.reduceat(typed_copies >= 0, roster.one_parent_starts, axis=1)
        parent = dosages[:, roster.parent_columns[roster.one_parent_families, 0]]
        usable &= (parent >= 0) & complete[:, roster.one_parent_families]
        if use_het is not None:
            usable[use_het] = False
        mean_transmission = (
            np.add.reduceat(typed_copies.astype(np.float32), roster.one_parent_starts, axis=1)
            / roster.one_parent_sizes
        )
        correction = np.where(usable, mean_transmission - 0.5 * parent, 0).astype(np.float32)
        z[:, roster.one_parent_children] += correction[:, roster.one_parent_family_for_child]
        supported = int(usable.sum())
    if copy_tracks is not None:
        copy_tracks.adjust(roster, z, offspring_dosage, complete, typed_copies, usable,
                           use_het, chrom, cm)
    z[~complete[:, roster.family_for_child]] = 0
    if deviations_only:
        return z
    x = np.where(called, offspring_dosage - 2 * frequencies[:, None], 0).astype(np.float32)
    w = frequencies if weight_freq is None else weight_freq
    scale = np.sqrt(2 * w * (1 - w)).astype(np.float32)[:, None]
    return x / scale, z / scale, supported


def _cm_positions(block, chrom, pos, coordinate_map):
    if coordinate_map is None:
        if block.cm is None:
            raise ValueError("cM intervals require a genetic map or marker cM coordinates")
        coordinates = np.asarray(block.cm, dtype=float)
        if coordinates.shape != pos.shape:
            raise ValueError("cM and bp coordinate dimensions differ")
        return coordinates
    coordinates = np.full(len(pos), np.nan)
    for chromosome in np.unique(chrom):
        map_key = str(chromosome).removeprefix("chr")
        selected = chrom == chromosome
        if isinstance(coordinate_map, GeneticMap):
            coordinates[selected] = coordinate_map(map_key, pos[selected])
        elif map_key in coordinate_map:
            bp, cm = coordinate_map[map_key]
            coordinates[selected] = np.interp(pos[selected], bp, cm, left=np.nan, right=np.nan)
    return coordinates


def _mask_sites(chrom, coordinates, ranges):
    keep = np.zeros(len(chrom), dtype=bool)
    for chromosome in np.unique(chrom):
        interval = ranges.get(str(chromosome).removeprefix("chr"))
        if interval is None:
            continue
        starts, ends = interval
        index = np.flatnonzero(chrom == chromosome)
        positions = coordinates[index]
        after_start = np.searchsorted(starts, positions, side="right") - 1
        keep[index] = (after_start >= 0) & (positions < ends[after_start])
    return keep


def _typed_copies(block, dosages, roster, origin, chrom, pos, coordinate_map):
    if block.transmitted is not None:
        if origin is not None or block.transmission_hap is not None:
            raise ValueError("Cannot combine automatic and explicit origin calls")
        values = np.asarray(block.transmitted)
        if values.shape != (len(dosages), len(roster.one_parent_children)) or not np.isin(values, [-1, 0, 1]).all():
            raise ValueError("Invalid inferred parental transmissions")
        return values
    if block.haplotypes is None:
        if block.transmission_hap is not None:
            raise ValueError("copy indices require phased haplotypes")
        if origin is not None:
            raise ValueError("origin intervals require a phased genotype input")
        return None
    phased_copies = np.asarray(block.haplotypes)
    if phased_copies.shape != (*dosages.shape, 2):
        raise ValueError("haplotype dimensions differ from dosage")
    if not len(roster.one_parent_children):
        return None
    if block.transmission_hap is not None:
        if origin is not None:
            raise ValueError("supply either interval origins or marker-level copy indices")
        all_sides = np.asarray(block.transmission_hap)
        if all_sides.shape != dosages.shape:
            raise ValueError("parental-haplotype array must match dosage dimensions")
        side = all_sides[:, roster.child_columns[roster.one_parent_children]]
        if not np.isin(side, [-1, 0, 1]).all():
            raise ValueError("invalid parental copy index")
    elif origin is not None:
        coord = pos
        if origin.unit == "cm":
            coord = _cm_positions(block, chrom, pos, coordinate_map)
        side = origin.sides(roster, chrom, coord)
    else:
        return None
    child_columns = roster.child_columns[roster.one_parent_children]
    child_copies = phased_copies[:, child_columns, :]
    good = ((child_copies == 0) | (child_copies == 1)).all(axis=2)
    if np.any(
        good
        & (dosages[:, child_columns] >= 0)
        & (child_copies.sum(axis=2) != dosages[:, child_columns])
    ):
        raise ValueError("phased copies disagree with a directly measured offspring dosage")
    return np.where(
        good & (side >= 0), np.where(side == 0, child_copies[:, :, 0], child_copies[:, :, 1]), -1
    ).astype(np.int8)


def _valid_name(value):
    return (
        isinstance(value, str)
        and bool(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", value))
        and value
        not in {
            "manifest.json",
            "ids.npy",
            "families.npy",
            "blocks.npy",
            "pedigree.tsv",
            "excluded_families.tsv",
        }
    )


def _normalize_symmetric(values, marker_count, tile_size=512):
    """Scale/distribute the computed triangle without repeatedly seeking a full row."""
    n = len(values)
    for start in range(0, n, tile_size):
        end = min(n, start + tile_size)
        block = np.tril(values[start:end, start:end]) / marker_count
        values[start:end, start:end] = block + np.tril(block, -1).T
        for col in range(0, start, tile_size):
            last = min(start, col + tile_size)
            block = values[start:end, col:last] / marker_count
            values[start:end, col:last] = block
            values[col:last, start:end] = block.T
    values.flush()


def _screen_block(b, roster, min_call_rate, min_maf, mask_ranges, coordinate_map,
                  diagnostics, *, count_maf=False):
    """Share the study marker panel between LD annotation and kernel scans."""
    d = _dosages(b.dosage)
    ids = np.asarray(b.variant_ids, dtype=str)
    chrom = np.asarray(b.chrom, dtype=str)
    pos = np.asarray(b.pos)
    if d.shape[1] != len(roster.samples) or any(
        arr.shape != (len(d),) for arr in (ids, chrom, pos)
    ):
        raise ValueError("marker or sample dimensions disagree")
    valid = d >= 0
    nc = valid.sum(axis=1)
    ac = np.where(valid, d, 0).sum(axis=1)
    an = 2 * np.maximum(nc, 1)
    freq = ac / an
    # Avoid placing REF-minor SNPs exactly on a frequency edge in the lower
    # band due to cancellation in 1 - p. Preserve historical external filters.
    maf = np.minimum(ac, an-ac) / an if count_maf else np.minimum(freq, 1-freq)
    keep = (nc >= min_call_rate * d.shape[1]) & (maf > 0) & (maf >= min_maf)
    diagnostics["failed_call_rate_or_maf"] += int((~keep).sum())
    coordinates = None
    if mask_ranges is not None:
        coordinates = _cm_positions(b, chrom, pos, coordinate_map)
        callable_sites = _mask_sites(chrom, coordinates, mask_ranges)
        diagnostics["outside_mask_after_qc"] += int(np.count_nonzero(keep & ~callable_sites))
        keep &= callable_sites
    return d, ids, chrom, pos, nc, freq, maf, keep, coordinates


@contextmanager
def _ld_workers(summary, requested):
    """Bound parallel packing and popcounts to the current job's allowance."""
    if summary is None or "sample_size" not in summary:
        yield
        return
    from numba import get_num_threads, set_num_threads
    from .resources import available_cpus
    if requested is not None and requested < 1:
        raise ValueError("LD needs a positive thread count")
    previous = get_num_threads()
    workers = min(previous, available_cpus(), 8 if requested is None else requested)
    summary["threads"] = int(workers)
    set_num_threads(workers)
    try:
        yield
    finally:
        set_num_threads(previous)


def _report_study_ld(summary, n_samples):
    print(f"Study LD used {summary['sample_size']} offspring from {summary['blocks']} available "
          f"pedigree blocks (seed {summary['seed']}). MAF used all {n_samples} sample columns.")
    for band, stats in summary["bands"].items():
        print(f"{band}: {stats['unsupported']}/{stats['variants']} undefined LD scores assigned "
              f"to LD-low, {stats['mac_lt5']} with fewer than five minor alleles in the LD panel.")
        if stats["unsupported"] > .05 * stats["variants"]:
            print(f"Warning: over 5% of {band} lack LD estimates. Check the rare-site split "
                  "and consider a larger --ld-sample-size if more pedigrees are available.", file=sys.stderr, flush=True)
    sys.stdout.flush()


def _ld_panel(roster, size, seed):
    """Randomly order eligible children and take the first from each pedigree.

    The roster is already ordered by family ID and child ID. This gives nested
    panels independent of genotype column order, marker batch size and trait.
    """
    if not isinstance(size, (int, np.integer)) or size < 3:
        raise ValueError("LD sample size must be at least three")
    if not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError("LD seed must be a nonnegative integer")
    order = np.random.default_rng(seed).permutation(len(roster.ids))
    first = np.unique(roster.block[order], return_index=True)[1]
    if len(first) < 3:
        raise ValueError("Study LD requires at least three distinct pedigree blocks")
    return roster.child_columns[order[np.sort(first)[:size]]]


def _ld_annotations(source, roster, screen, origin, coordinate_map, copy_tracks, radius,
                    panel=None, cache=None):
    """Keep marker metadata only until the local LD window has closed."""
    if panel is None:
        from .rdr_family_ld import stream_family_ld
    else:
        from .ld import stream_study_ld

    def tiles():
        qc = Counter()
        for b in source:
            d, ids, chrom, pos, nc, freq, maf, keep, cm = screen(b, qc)
            # Resolve transmissions against the original phase, before discarding
            # haplotypes. Only dosages from the subsample enter study LD.
            writing = cache is not None and cache.file is not None
            if writing or (panel is None and keep.any()):
                tc = _typed_copies(b, d, roster, origin, chrom, pos, coordinate_map)
            if not keep.any():
                continue
            if writing:
                cache.write(d, tc, ids, chrom, nc, freq, maf, cm, keep)
            if panel is not None:
                z = d[np.ix_(keep, panel)]
            else:
                # The LD normalization is invariant to per-marker scale.
                z = _features(
                    d[keep], freq[keep].astype(np.float32), roster,
                    None if tc is None else tc[keep], copy_tracks=copy_tracks,
                    chrom=chrom[keep], cm=cm[keep] if copy_tracks is not None else None,
                    deviations_only=True,
                )
            chrom, ids, maf, pos = chrom[keep], ids[keep], maf[keep], pos[keep]
            for sl in np.split(np.arange(len(z)), np.flatnonzero(chrom[1:] != chrom[:-1]) + 1):
                yield str(chrom[sl[0]]).removeprefix("chr"), ids[sl], maf[sl], pos[sl], z[sl]

    seen_chrom = set()
    for chromosome, group in itertools.groupby(tiles(), key=lambda row: row[0]):
        if chromosome in seen_chrom:
            raise ValueError("LD requires contiguous, position-sorted chromosomes")
        seen_chrom.add(chromosome)
        pending = deque()

        def windows():
            for _, ids, maf, pos, z in group:
                pending.extend(zip(ids.tolist(), maf.tolist()))
                yield pos, z

        values = (stream_family_ld(windows(), roster.block, radius) if panel is None
                  else stream_study_ld(windows(), radius))
        for score, support in values:
            marker, maf = pending.popleft()
            if np.isinf(score) or (panel is None and support >= 2 and np.isnan(score)):
                raise ValueError("Non-finite LD at a supported marker")
            yield marker, maf, None if np.isnan(score) else float(score), int(support)
        if pending:
            raise ValueError("Incomplete LD window")


def _snp_catalog(connection, bins_file, maf_ld_file, breaks, frequency_file=None, oriented=False,
                 *, ld_rows=None, ld_summary=None, stage=None):
    """Index all streamed variant IDs and any reference annotations on disk."""
    connection.execute("PRAGMA cache_size=-8192")  # KiB
    connection.execute("PRAGMA temp_store=FILE")
    connection.execute("PRAGMA journal_mode=OFF")
    connection.execute("CREATE TABLE seen (id TEXT PRIMARY KEY) WITHOUT ROWID")
    if not bins_file and not maf_ld_file and not frequency_file and ld_rows is None:
        return []
    fields = "maf REAL, a1 TEXT, a2 TEXT, a1_freq REAL"
    connection.execute(
        f"CREATE TABLE annotation (id TEXT PRIMARY KEY, label TEXT, {fields}) WITHOUT ROWID"
    )
    try:
        if bins_file:
            data = ((r["variant_id"], r["bin"]) for r in records(bins_file, ["variant_id", "bin"]))
            connection.executemany("INSERT INTO annotation (id, label) VALUES (?, ?)", data)
        elif frequency_file:
            def frequencies():
                for row in records(frequency_file, ["variant_id", "a1", "a2", "a1_freq"]):
                    a1, a2, f = oriented_frequency(row)
                    yield row["variant_id"], "common", min(f, 1-f), a1, a2, f

            connection.executemany("INSERT INTO annotation VALUES (?, ?, ?, ?, ?, ?)", frequencies())
        else:
            edges = _maf_breaks(breaks)
            connection.execute(
                f"CREATE TABLE reference (id TEXT PRIMARY KEY, band INTEGER, ld REAL, {fields}, "
                "support INTEGER) WITHOUT ROWID"
            )
            required = ["variant_id", "maf", "ld_score"]
            if oriented:
                required += ["a1", "a2", "a1_freq"]

            def reference_rows():
                if ld_rows is not None:
                    for marker, maf, ld, support in ld_rows:
                        yield marker, bisect_right(edges, maf) + 1, ld, maf, None, None, None, support
                    return
                for row in records(maf_ld_file, required):
                    maf, ld = float(row["maf"]), float(row["ld_score"])
                    if not (0 <= maf <= 0.5 and math.isfinite(ld) and ld >= 0):
                        raise ValueError("invalid MAF/LD reference annotation")
                    alleles = oriented_frequency(row, maf) if oriented else (None, None, None)
                    yield row["variant_id"], bisect_right(edges, maf) + 1, ld, maf, *alleles, None

            connection.executemany(
                "INSERT INTO reference VALUES (?, ?, ?, ?, ?, ?, ?, ?)", reference_rows()
            )
            connection.execute("CREATE INDEX reference_order ON reference (band, ld)")
            study_ld = ld_summary is not None and "sample_size" in ld_summary
            count_mac = "sum(support < 5)" if study_ld else "NULL"
            sizes = list(connection.execute(
                f"SELECT band, count(ld), count(*), {count_mac} FROM reference GROUP BY band ORDER BY band"))
            for band, size, total, low_mac in sizes:
                # Read one or two middle ordered values; median ties enter LD-low.
                middle = connection.execute(
                    "SELECT ld FROM reference WHERE band=? AND ld IS NOT NULL ORDER BY ld LIMIT ? OFFSET ?",
                    (band, 2 - size % 2, (size - 1) // 2),
                )
                median = float(np.mean([row[0] for row in middle])) if size else None
                if ld_rows is not None:
                    ld_summary["bands"][f"maf{band}"] = dict(
                        variants=total, unsupported=total-size, median=median)
                    if study_ld:
                        ld_summary["bands"][f"maf{band}"]["mac_lt5"] = int(low_mac)
                connection.execute(
                    "INSERT INTO annotation SELECT id, CASE WHEN ld IS NULL OR ld <= ? THEN ? ELSE ? END, "
                    "maf, a1, a2, a1_freq FROM reference WHERE band=?",
                    (median, f"maf{band}_ld_low", f"maf{band}_ld_high", band),
                )
            if ld_rows is not None:
                if not any(size for _, size, _, _ in sizes):
                    if study_ld:
                        raise ValueError("No retained marker varies in the LD sample with at least three calls")
                    raise ValueError("No retained marker has two informative pedigree blocks for family LD")
                field = "ld_mac" if study_ld else "informative_blocks"
                with gzip.open(stage / ld_summary["file"], "wt", compresslevel=2) as out:
                    out.write(f"variant_id\tmaf\tld_score\t{field}\tbin\n")
                    for marker, maf, ld, support, label in connection.execute(
                        "SELECT id, r.maf, ld, support, label FROM reference r "
                        "JOIN annotation USING (id) ORDER BY id"
                    ):
                        value = "NA" if ld is None else ld
                        out.write(f"{marker}\t{maf}\t{value}\t{support}\t{label}\n")
            connection.execute("DROP TABLE reference")
    except sqlite3.IntegrityError as exc:
        raise ValueError("duplicate variant ID in SNP reference annotation") from exc
    return [
        row[0] for row in connection.execute("SELECT DISTINCT label FROM annotation ORDER BY label")
    ]


def _labels_from_catalog(connection, ids, with_maf=False, block=None):
    lookup = {}
    fields = "id, label, maf" if block is None else "id, label, maf, a1, a2, a1_freq"
    # Older SQLite installations allow 999 bound parameters per statement.
    for start in range(0, len(ids), 900):
        chunk = ids[start : start + 900].tolist()
        placeholders = ",".join("?" for _ in chunk)
        for marker, *v in connection.execute(
                f"SELECT {fields} FROM annotation WHERE id IN ({placeholders})", chunk):
            lookup[marker] = v
    labels = np.asarray([lookup.get(marker, ("", None))[0] for marker in ids])
    if not with_maf and block is None:
        return labels
    maf = np.asarray([lookup.get(marker, ("", None))[1] for marker in ids], dtype=float)
    if block is None:
        return labels, maf
    if np.shape(block.ref) != ids.shape or np.shape(block.alt) != ids.shape:
        raise ValueError("Unphased duo contrasts require explicit allele labels")
    ref, alt = np.asarray(block.ref, dtype=str), np.asarray(block.alt, dtype=str)
    freq = np.full(len(ids), np.nan)
    for i, marker in enumerate(ids):
        if marker in lookup:
            freq[i] = align_frequency(ref[i].upper(), alt[i].upper(), *lookup[marker][2:])
    return labels, maf, freq


def build_snp_grms(
    blocks,
    sample_ids,
    pedigree,
    out,
    *,
    genotyped=None,
    variant_bins=None,
    bins_file=None,
    maf_ld_file=None,
    study_ld=False,
    ld_sample_size=DEFAULT_LD_SAMPLE_SIZE,
    ld_seed=87131,
    ld_threads=None,
    ld_cache_dir=None,
    family_ld=False,
    family_ld_radius=500000,
    maf_breaks=(0.01, 0.10),
    origins=None,
    coordinate_map=None,
    mask=None,
    min_maf=0.05,
    min_call_rate=0.99,
    reference_weights=False,
    frequency_file=None,
    duo_het_below=None,
    transmission_qc=False,
    copy_reference=False,
    sibling_states=None,
    hbd=None,
    buffer_mib=0,
    sparse_updates=False,
    pilot=None,
    reopen=None,
    origin_info=None,
    roster=None,
):
    """Write per-bin K and Q from an iterator of SNPBlock objects.

    Frequencies and call rates use all supplied sample columns. The optional
    genotyped ID set restricts family availability. A bin mapping selects only
    its named variants, otherwise all QC-passing variants enter the 'common'
    bin (including lower-frequency variants if min_maf is reduced). Alleles
    are centered at 2p. Missing allele counts contribute zero to K after
    centering. Both kernels use an equal per-marker weight within the bin.
    Optional mask is a native callable-interval TSV (chrom, start_cm, end_cm).
    Set study_ld=True for local dosage LD in a seeded panel of offspring,
    or family_ld=True to split the same MAF bands by transmission LD.
    Set ld_cache_dir to a scratch directory to cache QC-passing hard calls
    and resolved transmissions for the matrix and randomized SE scans. The
    input must already include phase information needed for fitting. A
    repeatable source or reopen() allows a fallback if scratch is exhausted.
    Use bins_file or maf_ld_file to stream large reference annotations to a
    temporary SQLite index. The Python variant_bins mapping is in memory.
    """
    if copy_reference and (not sibling_states or not mask):
        raise ValueError("--copy-reference needs --sibling-states and --mask")
    if not copy_reference and (sibling_states or hbd):
        raise ValueError("For SNP matrices, --sibling-states and --hbd apply only with --copy-reference")
    if reference_weights and maf_ld_file is None and frequency_file is None:
        raise ValueError("--reference-weights requires --maf-ld or --allele-frequencies")
    if duo_het_below is not None:
        if not 0 < duo_het_below <= .5:
            raise ValueError("--duo-het-below must be in (0, 0.5]")
        if not (maf_ld_file or frequency_file):
            raise ValueError("--duo-het-below requires --maf-ld or --allele-frequencies with a1, a2 and a1_freq")
    if not 0 <= min_maf <= 0.5 or not 0 <= min_call_rate <= 1:
        raise ValueError("invalid MAF or call rate")
    out = Path(out)
    if out.exists():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    if roster is None:
        roster = FamilyRoster(sample_ids, pedigree, genotyped)
    elif not np.array_equal(roster.samples, sample_ids):
        raise ValueError("Family roster and genotype sample order differ")
    n = len(roster.ids)
    mask_ranges = None
    if mask is not None:
        mask_ranges = {}
        intervals, _, _ = mask_and_origins(mask, None)
        for chromosome, items in intervals.items():
            starts, ends, _ = zip(*items.ranges)
            mask_ranges[str(chromosome).removeprefix("chr")] = (
                np.asarray(starts),
                np.asarray(ends),
            )
    copy_tracks = None
    if copy_reference:
        from .rdr_copies import MarkerReferences
        copy_tracks = MarkerReferences(roster, sibling_states, intervals, hbd, tmpdir=out.parent)
    origin = OriginCalls(origins) if isinstance(origins, (str, os.PathLike)) else origins
    if study_ld + family_ld + sum(item is not None for item in (variant_bins, bins_file, maf_ld_file, frequency_file)) > 1:
        raise ValueError("supply only one variant bin assignment")
    internal_ld = study_ld or family_ld
    ld_kind = "study_ld" if study_ld else "family_ld"
    if ld_cache_dir is not None and not internal_ld:
        raise ValueError("An LD cache requires study or family LD")
    if internal_ld:
        repeatable = reopen is not None or iter(blocks) is not blocks
        if ld_cache_dir is None and not repeatable:
            raise ValueError("Study or family LD needs repeatable blocks or a reopen function")
        if roster.dependency_block_conflicts:
            raise ValueError("Group overlapping families and direct ancestors in the same block_id for LD")
        if family_ld and len(np.unique(roster.block)) < 2:
            raise ValueError("Family LD requires at least two independent pedigree blocks")
        if not isinstance(family_ld_radius, (int, np.integer)) or family_ld_radius < 0:
            raise ValueError("LD radius must be a nonnegative number of base pairs")

    def screen(b, diagnostics):
        return _screen_block(b, roster, min_call_rate, min_maf, mask_ranges, coordinate_map,
                             diagnostics, count_maf=internal_ld or bins_file is not None)

    with tempfile.TemporaryDirectory(dir=out.parent) as td, closing(
        sqlite3.connect(Path(td) / "markers.sqlite")
    ) as catalog, ExitStack() as scratch:
        stage = Path(td) / "cache"
        stage.mkdir()
        ld_rows, ld_summary = None, None
        cache = None
        read = 0
        qc = Counter()

        def register(ids):
            # Include rejected variants in both the duplicate check and the
            # input count, even though they never enter the packed cache.
            nonlocal read
            try:
                catalog.executemany("INSERT INTO seen VALUES (?)", ((v,) for v in ids.tolist()))
            except sqlite3.IntegrityError as exc:
                raise ValueError("duplicate input variant IDs") from exc
            read += len(ids)

        def screen_ld(b, diagnostics):
            if cache is None:
                return screen(b, diagnostics)
            result = screen(b, qc)
            register(result[1])
            return result

        if internal_ld:
            ld_summary = dict(file=ld_kind+".tsv.gz", radius_bp=int(family_ld_radius),
                                  maf_breaks=_maf_breaks(maf_breaks).tolist(), bands={},
                                  blocks=len(np.unique(roster.block)), unsupported_assignment="ld_low")
            panel = None
            if study_ld:
                panel = _ld_panel(roster, ld_sample_size, ld_seed)
                ld_summary.update(sample_size=len(panel), requested_size=int(ld_sample_size),
                                  seed=int(ld_seed), sampling="first_per_block_in_shuffled_offspring")
            if ld_cache_dir is not None:
                from .rdr_snp_cache import LDCache

                max_bins = 2 * (1 + len(ld_summary["maf_breaks"]))
                matrix_bytes = 0 if pilot is not None else 8 * n * n * max_bins
                cache = scratch.enter_context(LDCache(ld_cache_dir, out.parent, matrix_bytes, repeatable))
                ld_summary["cache"] = cache.stats
            ld_rows = _ld_annotations(blocks, roster, screen_ld, origin, coordinate_map,
                                      copy_tracks, family_ld_radius, panel, cache)
            before = dict(copy_tracks.qc) if copy_tracks is not None else None
        with _ld_workers(ld_summary, ld_threads):
            indexed_names = _snp_catalog(catalog, bins_file, maf_ld_file, maf_breaks,
                                         frequency_file, duo_het_below is not None,
                                         ld_rows=ld_rows, ld_summary=ld_summary, stage=stage)
        if study_ld and origin_info is not None:
            _report_study_ld(ld_summary, len(sample_ids))
        cached = cache is not None and cache.ready()

        def marker_source():
            if cached:
                return cache.replay(len(sample_ids), len(roster.one_parent_children))
            return reopen() if reopen is not None else blocks

        if internal_ld:
            if before is not None:
                copy_tracks.qc.update(before)
            if cached and origin_info is not None:
                print(f"Reusing {cache.stats['variants']:,} SNPs from "
                      f"{cache.stats['bytes']:,} bytes of temporary LD cache.", flush=True)
            if cache is not None and not cached:
                # Discard preliminary counts. Validate the reopened input in
                # the same way as an explicitly uncached analysis.
                catalog.execute("DELETE FROM seen")
                qc.clear()
                read = 0
        if bins_file or maf_ld_file or frequency_file or internal_ld:
            names = indexed_names
        else:
            names = sorted(set(variant_bins.values())) if variant_bins is not None else ["common"]
        if not names or not all(_valid_name(v) for v in names):
            raise ValueError("invalid SNP-group names")
        if pilot is not None:
            if buffer_mib or sparse_updates:
                raise ValueError("Matrix update options do not apply to direct randomized fits")
            pilot.start(roster, names)
        else:
            from .rdr_compute import marker_updates
            buffer_mib, sparse_updates = marker_updates(n, len(names), min_maf, buffer_mib, sparse_updates)
            accumulator = Accumulator(n, len(names), buffer_mib*1024**2, sparse_updates)
        mats = {}
        counts = Counter()
        support = Counter()
        het_support = defaultdict(Counter)
        check = TransmissionQC(roster) if transmission_qc or duo_het_below is not None else None

        def consume(source, callback=None):
            # A fitted randomized SE requires a second scan with the same
            # filtering, transmission coding and binning. Keep the annotation
            # index open and only count observations during the first scan.
            second = callback is not None
            diagnostics = Counter() if second else qc
            heterozygosity = defaultdict(Counter) if second else het_support
            retained = 0
            for b in source:
                if cached:
                    d, ids, chrom, nc, freq, maf, coordinates, tc = b
                    keep = np.ones(len(d), dtype=bool)
                else:
                    d, ids, chrom, pos, nc, freq, maf, keep, coordinates = screen(b, diagnostics)
                    if not second:
                        register(ids)
                    tc = _typed_copies(b, d, roster, origin, chrom, pos, coordinate_map)
                m = len(d)
                if internal_ld:
                    bin_ids, ref_maf = _labels_from_catalog(catalog, ids, with_maf=True)
                    if not np.array_equal(keep, bin_ids != "") or not np.array_equal(maf[keep], ref_maf[keep]):
                        raise ValueError("Retained markers or MAF changed between LD and matrix scans")
                    retained += int(keep.sum())
                elif duo_het_below is not None:
                    bin_ids, ref_maf, oriented = _labels_from_catalog(catalog, ids, block=b)
                    use_het = ref_maf < duo_het_below
                elif reference_weights:
                    bin_ids, ref_maf = _labels_from_catalog(catalog, ids, with_maf=True)
                elif bins_file or maf_ld_file or frequency_file:
                    bin_ids = _labels_from_catalog(catalog, ids)
                elif variant_bins is not None:
                    bin_ids = np.asarray([variant_bins.get(v, "") for v in ids])
                else:
                    bin_ids = np.repeat("common", m)
                diagnostics["unassigned_after_qc"] += int(np.count_nonzero(keep & (bin_ids == "")))
                for name in np.unique(bin_ids[keep]):
                    if not name:
                        continue
                    sel = keep & (bin_ids == name)
                    if pilot is None and name not in mats:
                        folder = stage / name
                        folder.mkdir()
                        mats[name] = [
                            np.lib.format.open_memmap(
                                folder / (k + ".npy"),
                                mode="w+",
                                dtype=np.float32,
                                shape=(n, n),
                                fortran_order=True,
                            )
                            for k in ("K", "Q")
                        ]
                    panel = freq[sel].astype(np.float32)
                    w = ref_maf[sel].astype(np.float32) if reference_weights else panel
                    if not ((w > 0) & (w < 1)).all():
                        raise ValueError("Nonpositive allele variance for a passing reference variant")
                    het_freq = None
                    if duo_het_below is not None:
                        het_freq = np.where(use_het[sel], oriented[sel], np.nan)
                        heterozygosity[name]["markers"] += int(np.count_nonzero(use_het[sel]))
                    selected = d[sel]
                    if not second and check is not None:
                        check.add(selected, chrom[sel], name, nc[sel],
                                  None if duo_het_below is None else oriented[sel])
                    x, z, contrib = _features(
                        selected, panel, roster, None if tc is None else tc[sel], w,
                        het_frequency=het_freq, het_qc=heterozygosity[name], copy_tracks=copy_tracks,
                        chrom=chrom[sel], cm=coordinates[sel] if copy_tracks is not None else None,
                    )
                    del selected
                    base = (2*(panel > .5).astype(np.float32)-2*panel) / np.sqrt(2*w*(1-w))
                    if second:
                        callback(name, x, z, base)
                        continue
                    if pilot is not None:
                        pilot.add(name, x, z, base)
                    else:
                        accumulator.add((name, "K"), mats[name][0], x, base)
                        accumulator.add((name, "Q"), mats[name][1], z)
                    counts[name] += int(sel.sum())
                    support[name] += contrib
            if internal_ld and retained != sum(b["variants"] for b in ld_summary["bands"].values()):
                raise ValueError("Retained marker count changed after LD scan")

        consume(marker_source() if internal_ld else blocks)

        def replay(callback):
            if not cached and reopen is None and iter(blocks) is blocks:
                raise ValueError("Provide a fresh marker iterator for fitted randomized SEs")
            before = dict(copy_tracks.qc) if copy_tracks is not None else None
            consume(marker_source(), callback)
            if before is not None:
                copy_tracks.qc.update(before)

        if any(not counts[name] for name in names):
            raise ValueError("a requested SNP group has no retained variants")
        if pilot is not None:
            manifest = dict(
                format="snipar-randomized-fit-v1", result=pilot.save(stage, replay),
                parental_origin=origin_info,
                bins=[dict(name=name, markers=counts[name], supported_duo_family_loci=support[name],
                           possible_duo_family_loci=int(len(roster.one_parent_families)*counts[name]),
                           heterozygosity=dict(het_support[name])) for name in names],
                samples=len(sample_ids), children=n, variants_read=read,
                families_by_typed_parents=np.bincount(roster.typed_parent_counts, minlength=3).tolist(),
                marker_weight_source="reference" if reference_weights else "sample",
                duo_het_below=duo_het_below, min_maf=min_maf, min_call_rate=min_call_rate,
                callable_mask_applied=mask is not None, qc=dict(qc),
            )
            if internal_ld:
                manifest[ld_kind] = ld_summary
            if copy_tracks is not None:
                manifest["copy_reference"] = copy_tracks.qc
            if check is not None:
                manifest["transmission_qc"] = check.save(stage)
            (stage/"manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
            os.rename(stage, out)
            return manifest
        descriptors = []
        for name in names:
            updates = {}
            for key, values in zip(("K", "Q"), mats[name]):
                updates[key] = accumulator.finish((name, key), values)
                _normalize_symmetric(values, counts[name])
            descriptors.append(
                dict(
                    name=name,
                    K=f"{name}/K.npy",
                    Q=f"{name}/Q.npy",
                    markers=counts[name],
                    supported_duo_family_loci=support[name],
                    possible_duo_family_loci=int(len(roster.one_parent_families)*counts[name]),
                    heterozygosity=dict(het_support[name]),
                    updates=updates,
                )
            )
        manifest = dict(
            **write_roster(stage, roster),
            parental_origin=origin_info,
            bins=descriptors,
            dependency_block_conflicts=roster.dependency_block_conflicts,
            samples=len(sample_ids),
            children=n,
            variants_read=read,
            families_by_typed_parents=np.bincount(roster.typed_parent_counts, minlength=3).tolist(),
            marker_weight_source="reference" if reference_weights else "sample",
            duo_het_below=duo_het_below,
            marker_buffer_mib=buffer_mib,
            markers_per_buffer=accumulator.rows,
            sparse_updates=sparse_updates,
            min_maf=min_maf,
            min_call_rate=min_call_rate,
            callable_mask_applied=mask is not None,
            qc=dict(qc),
            scale="mean per-SNP allele-variance standardized",
        )
        if internal_ld:
            manifest[ld_kind] = ld_summary
        if copy_tracks is not None:
            manifest["copy_reference"] = copy_tracks.qc
        if check is not None:
            manifest["transmission_qc"] = check.save(stage)
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        os.rename(stage, out)
    return manifest


def _maf_breaks(breaks):
    edges = np.asarray(breaks, float)
    if (
        edges.ndim != 1
        or np.any(~np.isfinite(edges))
        or np.any(np.diff(edges) <= 0)
        or np.any((edges <= 0) | (edges >= 0.5))
    ):
        raise ValueError("invalid MAF/LD bin edges")
    return edges


def maf_ld_groups(ids, maf, ld_score, breaks=(0.01, 0.10)):
    """Split prespecified reference SNPs by MAF and median LD within MAF stratum.

    A SNP at a MAF breakpoint enters the upper stratum. Ties at the LD median
    enter the lower group. The supplied reference annotation fixes grouping
    before phenotype analysis or observation of the offspring transmissions.
    """
    ids = np.asarray(ids, dtype=str)
    maf = np.asarray(maf, float)
    ld = np.asarray(ld_score, float)
    edges = _maf_breaks(breaks)
    if (
        ids.ndim != 1
        or not len(ids)
        or len(set(ids)) != len(ids)
        or maf.shape != ids.shape
        or ld.shape != ids.shape
        or np.any(~np.isfinite(ld))
        or np.any(ld < 0)
        or np.any(~np.isfinite(maf))
        or np.any((maf < 0) | (maf > 0.5))
    ):
        raise ValueError("invalid MAF/LD reference annotation or bin edges")
    group = np.searchsorted(edges, maf, side="right")
    output = {}
    for b in np.unique(group):
        select = group == b
        med = np.median(ld[select])
        for k, s in zip(ids[select], ld[select]):
            output[k] = f"maf{b+1}_ld_" + ("low" if s <= med else "high")
    return output


def _attach_phase(blocks, roster, phase_ids, phase_blocks, *, automatic=False):
    """Harmonize a distinct phased scaffold. A common locus-level concordance
    rule is applied to all one-parent families. Direct K uses the entire panel.
    """
    lookup = {v: j for j, v in enumerate(phase_ids)}
    needed = np.unique(
        np.r_[
            roster.child_columns[roster.one_parent_children],
            roster.parent_columns[roster.one_parent_families, 0],
        ]
    )
    if not all(roster.samples[k] in lookup for k in needed):
        raise ValueError("phase VCF lacks one-parent family members")
    dest = np.array([lookup[roster.samples[k]] for k in needed], dtype=int)

    def sites():
        prev = None
        for p in phase_blocks:
            for j, (chrom, bp) in enumerate(zip(p.chrom, p.pos)):
                key = (int(chrom), int(bp))
                if prev is not None and key <= prev:
                    raise ValueError("phase scaffold needs unique, ordered coordinates")
                prev = key
                transmission = None if p.transmitted is None else p.transmitted[j]
                yield key, p.ref[j], p.alt[j], p.haplotypes[j], p.dosage[j], transmission

    refs = sites()
    ph = next(refs, None)
    previous = None
    for b in blocks:
        hp = np.full((*b.dosage.shape, 2), -1, np.int8)
        if automatic:
            b.transmitted = np.full((len(b.dosage), len(roster.one_parent_children)), -1, np.int8)
        for j, (chrom, bp) in enumerate(zip(b.chrom, b.pos)):
            key = (int(chrom), int(bp))
            if previous is not None and key <= previous:
                raise ValueError(
                    "direct panel needs unique, ordered coordinates when attaching phase"
                )
            previous = key
            while ph is not None and ph[0] < key:
                ph = next(refs, None)
            if ph is None or ph[0] != key:
                continue
            pair = (b.ref[j], b.alt[j])
            if pair != ph[1:3] and pair != ph[1:3][::-1]:
                continue
            copies = ph[3][dest]
            scaffold = ph[4][dest]
            if pair != ph[1:3]:
                copies = np.where(copies >= 0, 1 - copies, -1)
                scaffold = np.where(scaffold >= 0, 2 - scaffold, -1)
            direct = b.dosage[j, needed]
            # Discordant called dosages disqualify the site for every family,
            # including discordant slash calls for which phase is unavailable.
            seen = (direct >= 0) & (scaffold >= 0)
            if np.any(seen & (direct != scaffold)):
                continue
            hp[j, needed] = copies
            if automatic and ph[5] is not None:
                t = ph[5]
                b.transmitted[j] = t if pair == ph[1:3] else np.where(t >= 0, 1 - t, -1)
        b.haplotypes = hp
        yield b


def _phased_inputs(bgen, vcf, width, chromosomes, duos, args, info):
    from .read.bgen import phased_bgen
    from .vcf import _vcf_files, convert_vcf, vcf_blocks

    options = dict(chromosomes=chromosomes, duos=duos,
                   origin_map=args.genetic_map, threads=args.threads)
    if bgen:
        return phased_bgen(bgen, width, **options)
    paths = [path for pattern in vcf for _, path in _vcf_files(pattern, chromosomes)]
    samples, raw = vcf_blocks(paths, width, chromosomes)
    if not duos:
        return samples, raw

    def stream():
        seen = set()
        for path in paths:
            # Reuse the GWAS phase-set checks. Never propagate a copy label
            # across a phase break or treat slash-coded alleles as phased.
            with tempfile.TemporaryDirectory(prefix="snipar-rdr-vcf-") as folder:
                converted = convert_vcf(path, folder, chromosomes=chromosomes, output="auto",
                                        min_quality={}, snp_pass_or_dot=True)
                if seen.intersection(converted.chromosomes):
                    raise ValueError("Automatic origins require a single phased source per chromosome")
                seen.update(converted.chromosomes)
                if converted.bgen:
                    ids, blocks = phased_bgen([converted.bgen], width, **options)
                else:
                    unphased = set(info.get("unphased_chromosomes", []))
                    info["unphased_chromosomes"] = sorted(unphased.union(converted.chromosomes))
                    # Conversion already wrote a BED when phase was inconsistent.
                    # BED counts REF here. Restore the original ALT dosage and
                    # leave phase unsupported, including on a separate scaffold.
                    from .read.bed import bed_blocks
                    ids, blocks = bed_blocks(converted.bed, width, chromosomes)
                if set(ids) != set(samples):
                    raise ValueError("VCF files have different sample sets")
                lookup = {v: i for i, v in enumerate(ids)}
                order = None if ids == samples else [lookup[v] for v in samples]
                for block in blocks:
                    if not converted.bgen:
                        block.ref, block.alt = block.alt, block.ref
                        d = block.dosage
                        block.dosage = np.where(np.isfinite(d), 2 - d, -1).astype(np.int8)
                        block.haplotypes = np.full((*d.shape, 2), -1, np.int8)
                    if order is not None:
                        block.dosage = block.dosage[:, order]
                        block.haplotypes = block.haplotypes[:, order]
                    yield block

    return samples, stream()


def main(argv=None, *, randomized=False):
    prog = "snipar-rdr snp-rhe" if randomized else "snipar-rdr snp-grm"
    description = ("Randomized fit from genotypes or saved SNP matrices. Fitted genomic SEs use "
                   "two fit scans with genotypes, plus one annotation scan for internal LD. "
                   "No marker scans with --matrices."
                   if randomized else __doc__)
    parser = argparse.ArgumentParser(description=description, prog=prog)
    fmt = parser.add_mutually_exclusive_group(required=True)
    parser.add_argument(
        "--out", required=True, help=("New output directory for aggregate results" if randomized else
                                      "New output directory for full K/Q and pedigree metadata")
    )
    if randomized:
        from .rdr_snp_rhe_cli import add_arguments, fit_matrices, Pilot, print_result

        add_arguments(parser)
        fmt.add_argument("--matrices", type=Path, help="Reuse a snp-grm directory, including its pedigree and marker filters")
        # Only register fit options for saved inputs. This rejects all build
        # flags, including explicitly supplied defaults such as --min_maf 0.05.
        argv = list(sys.argv[1:] if argv is None else argv)
        if any(arg.split("=", 1)[0] == "--matrices" for arg in argv):
            parser.add_argument("--pedigree", help="Optional check against the pedigree saved by snp-grm")
            args = rdr_inputs.resolve_columns(parser.parse_args(argv))
            print_result(fit_matrices(args), args.out)
            return
    fmt.add_argument("--bed", "--bfile", dest="bfile", help="PLINK BED/BIM/FAM prefix with directly measured hard calls")
    fmt.add_argument(
        "--bgen", nargs="+",
        help="Phased diploid BGEN files or prefixes (@ for autosomes). Both haplotype calls must exceed 0.99.",
    )
    fmt.add_argument(
        "--vcf",
        nargs="+",
        help="Direct GT VCFs (.vcf or .vcf.gz); PASS/dot autosomal biallelic SNPs, unique IDs, same sample roster",
    )
    from .numrange import NumRangeAction, parseNumRange
    pedigree = parser.add_mutually_exclusive_group(required=not randomized)
    pedigree.add_argument("--pedigree", help=rdr_inputs.PED_HELP + (" Optional verification with --matrices." if randomized else ""))
    pedigree.add_argument("--king", help="KING FS/PO relationships. Supply --agesex.")
    parser.add_argument("--agesex", help="IID age sex table for --king")
    parser.add_argument("--chr_range", nargs="+", type=parseNumRange, action=NumRangeAction,
                        help="Autosomes to include, e.g. 1-22 or 22")
    parser.add_argument("--threads", type=int,
                        help="Threads for parental origin inference (default one) and dosage LD "
                             "(default up to eight, subject to CPU allowance)")
    add_map_argument(parser)
    parser.add_argument("--genome-build", choices=("GRCh37", "GRCh38"),
                        help="Bundled genetic positions assume GRCh38. Supply --map for GRCh37.")
    parser.add_argument("--no-auto-origins", action="store_true",
                        help="Disable the phased-data duoHMM and reproduce the no-origin analysis.")
    parser.add_argument(
        "--genotyped", help="Optional ID list limiting family availability, including parents and siblings"
    )
    phase_fmt = parser.add_mutually_exclusive_group()
    phase_fmt.add_argument(
        "--phase-bgen", nargs="+",
        help="Separate phased BGEN scaffold for automatic or supplied parental origins.",
    )
    phase_fmt.add_argument(
        "--phase-vcf",
        nargs="+",
        help="Optional separate family-phased scaffold in the same reference orientation; genomically sorted",
    )
    parser.add_argument(
        "--origins",
        help="Override automatic duoHMM with observed child,parent origin TSV: child_id, parent_id, chrom, start_bp/end_bp or start_cm/end_cm, hap (0/1)",
    )
    parser.add_argument(
        "--mask", help="Optional native callable mask for both kernels: chrom, start_cm, end_cm"
    )
    groups = parser.add_mutually_exclusive_group()
    groups.add_argument("--bins", help="TSV variant_id, bin; selects and groups markers")
    groups.add_argument(
        "--study-ld", action="store_true",
        help="Split full-sample MAF bands by local dosage LD in a random subsample of offspring, "
             "at most one per pedigree block. VCF input is cached during LD estimation by default",
    )
    cache_options = parser.add_mutually_exclusive_group()
    cache_options.add_argument("--ld-cache-dir", type=Path, metavar="DIR",
                               help="Temporary packed genotype cache for VCF input with --study-ld or "
                                    "--family-ld (default beside --out). Use approved local scratch")
    cache_options.add_argument("--no-ld-cache", action="store_true",
                               help="Reopen VCFs for fitting instead of caching during LD estimation")
    parser.add_argument("--ld-sample-size", type=int, metavar="N",
                        help=f"Maximum offspring sampled for --study-ld (default {DEFAULT_LD_SAMPLE_SIZE})")
    parser.add_argument("--ld-seed", type=int, metavar="SEED",
                        help="Random seed for --study-ld (default 87131)")
    groups.add_argument(
        "--family-ld", action="store_true",
        help="Split study MAF bands at median local transmission LD using the supplied families. "
             "Requires sorted markers and one extra genotype scan",
    )
    parser.add_argument("--ld-radius", "--family-ld-radius", type=int, metavar="BP",
                        help="Physical radius on each side for study or family LD (default 500000 bp)")
    groups.add_argument(
        "--maf-ld",
        help="Reference TSV variant_id, maf, ld_score; splits LD at within-MAF-band median",
    )
    groups.add_argument(
        "--allele-frequencies",
        help="Select a single marker group using an independent TSV with variant_id, a1, a2, a1_freq",
    )
    parser.add_argument("--copy-reference", action="store_true",
                        help="research option to use distinct observed copies on untyped sides of families with three or more genotyped full siblings")
    parser.add_argument("--sibling-states", help="phased sibling IBD states in cM for --copy-reference")
    parser.add_argument("--hbd", help="optional HBD track for --copy-reference. Use ordinary sibling means over HBD intervals")
    parser.add_argument(
        "--transmission-qc", action="store_true",
        help="Audit offspring heterozygosity in complete trios by chromosome, bin and call rate. "
             "Writes aggregate transmission_qc.tsv without changing marker selection",
    )
    parser.add_argument(
        "--duo-het-below", type=float,
        help="Research option: below this external MAF use the child heterozygosity contrast "
             "in all one-parent families. Requires a1, a2, a1_freq in the reference",
    )
    parser.add_argument(
        "--maf-breaks",
        type=float,
        nargs="+",
        default=[0.01, 0.10],
        help="MAF boundaries for --study-ld, --family-ld or --maf-ld",
    )
    parser.add_argument(
        "--min_maf", "--min-maf",
        type=float,
        default=0.05,
        help="Direct-panel MAF inclusion threshold (default 0.05). Lower explicitly for rare bins",
    )
    parser.add_argument("--min-call-rate", "--min_call_rate", type=float, default=0.99)
    parser.add_argument("--block-size", type=int, default=256, help="Markers per input batch")
    if not randomized:
        parser.add_argument("--buffer-mib", type=int,
                            help="Marker batches across bins in MiB (automatic up to 512, zero disables)")
        parser.add_argument("--sparse-updates", action=argparse.BooleanOptionalAction,
                            help="Use carrier-pair updates for sparse rows (automatic for large rare-variant runs)")
    parser.add_argument("--reference-weights", action="store_true",
                        help="Use fixed 2p(1-p) weights from --maf-ld or --allele-frequencies")
    args = rdr_inputs.resolve_columns(parser.parse_args(argv))
    if randomized and args.matrices is not None:
        parser.error("Use the full --matrices option for a snp-grm bundle")
    if not args.pedigree and not args.king:
        parser.error("Genotype input requires --pedigree or --king")
    if args.block_size < 1:
        parser.error("--block-size must be positive")
    if args.ld_radius is not None and (not (args.study_ld or args.family_ld) or args.ld_radius < 0):
        parser.error("--ld-radius needs --study-ld or --family-ld and a nonnegative radius in bp")
    if not args.study_ld and (args.ld_sample_size is not None or args.ld_seed is not None):
        parser.error("--ld-sample-size and --ld-seed require --study-ld")
    if args.ld_sample_size is not None and args.ld_sample_size < 3:
        parser.error("--ld-sample-size must be at least 3")
    if args.ld_seed is not None and args.ld_seed < 0:
        parser.error("--ld-seed must be nonnegative")
    cacheable = bool(args.vcf and (args.study_ld or args.family_ld))
    if not cacheable and (args.ld_cache_dir is not None or args.no_ld_cache):
        parser.error("LD cache options require --vcf with --study-ld or --family-ld")
    if args.ld_cache_dir is not None and not args.ld_cache_dir.is_dir():
        parser.error("--ld-cache-dir must be an existing scratch directory")
    use_cache = cacheable and not args.no_ld_cache
    cache_dir = (args.ld_cache_dir or Path(args.out).parent) if use_cache else None
    typed = list(rdr_inputs.participant_ids(args.genotyped)) if args.genotyped else None

    chromosomes = args.chr_range or list(range(1, 23))
    ld_threads = args.threads
    if args.threads is None:
        args.threads = 1
    if not set(map(str, chromosomes)) <= AUTOSOMES or args.threads < 1:
        parser.error("Use autosomes 1-22 and positive --threads")
    if args.king or args.agesex:
        from .genotype_cli import load_analysis_pedigree

        args.imp = None
        native, _ = load_analysis_pedigree(args)
        args.pedigree = list(rdr_inputs.native_families(native.tolist()))
    separate = bool(args.phase_vcf or args.phase_bgen)
    phased = separate or not args.bfile
    if args.bfile and args.origins and not separate:
        parser.error("origins on unphased BED require a separate --phase-vcf or --phase-bgen")
    if args.no_auto_origins and (args.origins or separate):
        parser.error("--no-auto-origins cannot be combined with --origins or a phase scaffold")
    automatic = phased and not args.origins and not args.no_auto_origins
    args.genetic_map = GeneticMap(args.map, genome_build=args.genome_build)
    info = dict(method="supplied" if args.origins else "duoHMM" if automatic else "none",
                separate_scaffold=separate, genetic_map=automatic,
                map_source=("supplied" if args.map else "deCODE_GRCh38") if automatic else None)

    def inputs(roster=None, *, dosage_only=False):
        from .read.bed import bed_blocks
        if args.bfile:
            sample, source = bed_blocks(args.bfile, args.block_size, chromosomes)
        else:
            sample, source = _phased_inputs(args.bgen, args.vcf, args.block_size, chromosomes, (), args, info)
        if roster is None:
            roster = FamilyRoster(sample, args.pedigree, typed)
        info["duos"] = len(roster.one_parent_children)
        if dosage_only:
            return sample, source, roster
        duos = roster.one_parent_child_parent_ids if automatic else ()
        if separate:
            phase_ids, phase = _phased_inputs(args.phase_bgen, args.phase_vcf, args.block_size,
                                              chromosomes, duos, args, info)
            source = _attach_phase(source, roster, phase_ids, phase, automatic=automatic)
        elif duos:
            sample, source = _phased_inputs(args.bgen, args.vcf, args.block_size, chromosomes, duos, args, info)
        return sample, source, roster

    sample, blocks, roster = inputs(dosage_only=args.study_ld and not use_cache)

    def reopen():
        new_sample, fresh, _ = inputs(roster)
        if not np.array_equal(sample, new_sample):
            raise ValueError("Sample order changed between marker scans")
        return fresh

    origin = OriginCalls(args.origins) if args.origins else None
    manifest = build_snp_grms(
        blocks,
        sample,
        args.pedigree,
        args.out,
        genotyped=typed,
        bins_file=args.bins,
        maf_ld_file=args.maf_ld,
        study_ld=args.study_ld,
        ld_sample_size=DEFAULT_LD_SAMPLE_SIZE if args.ld_sample_size is None else args.ld_sample_size,
        ld_seed=87131 if args.ld_seed is None else args.ld_seed,
        ld_threads=ld_threads,
        ld_cache_dir=cache_dir,
        family_ld=args.family_ld,
        family_ld_radius=500000 if args.ld_radius is None else args.ld_radius,
        maf_breaks=args.maf_breaks,
        origins=origin,
        coordinate_map=args.genetic_map,
        mask=args.mask,
        min_maf=args.min_maf,
        min_call_rate=args.min_call_rate,
        reference_weights=args.reference_weights,
        frequency_file=args.allele_frequencies,
        duo_het_below=args.duo_het_below,
        transmission_qc=args.transmission_qc,
        copy_reference=args.copy_reference,
        sibling_states=args.sibling_states,
        hbd=args.hbd,
        buffer_mib=getattr(args, "buffer_mib", 0),
        sparse_updates=getattr(args, "sparse_updates", False),
        pilot=Pilot(args) if randomized else None,
        reopen=reopen,
        origin_info=info,
        roster=roster,
    )
    if args.family_ld:
        summary = manifest["family_ld"]
        unsupported = sum(b["unsupported"] for b in summary["bands"].values())
        print(f"Family LD used {summary['blocks']} pedigree blocks. "
              f"{unsupported} markers with fewer than two informative blocks assigned to LD-low. "
              f"See {summary['file']} and manifest.json.")
    if info.get("unphased_chromosomes"):
        print("No consistent VCF phase for chromosome(s):", *info["unphased_chromosomes"])
    if info["duos"]:
        called = sum(b["supported_duo_family_loci"] for b in manifest["bins"])
        possible = sum(b["possible_duo_family_loci"] for b in manifest["bins"])
        print(f"Parental origin ({info['method']}): {called:,}/{possible:,} supported one-parent family loci.")
        if not called and args.duo_het_below is None:
            print("Warning: no typed-parent transmissions used. Singleton duos supply no marker deviation.")
    if "transmission_qc" in manifest:
        report = manifest["transmission_qc"]
        print(f"Masked-parent check on {report['two_parent_families']} families: "
              f"{Path(args.out) / report['file']}")
    if randomized:
        print_result(manifest, args.out)
        return
    print(
        f"Built {len(manifest['bins'])} SNP kernel group(s) for {manifest['children']} offspring."
    )


if __name__ == "__main__":
    main()
