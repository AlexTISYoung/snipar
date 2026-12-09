"""Direct SNP relationships and observed family segregation, streamed by marker.

Every matrix in a bin is divided by that bin's number of retained SNPs. The
dosage kernel K and segregation kernel Q use the same allele and 2p(1-p)
standardization. Rows include all eligible *genotyped* children. No phenotype
is used to select family members, determine parental origin, or compute a
sibling reference mean. Phenotype rosters can be aligned at fit time.
"""
import argparse
from bisect import bisect_right
from contextlib import closing
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
import itertools
import json
import math
import os
from pathlib import Path
import re
import sqlite3
import tempfile

import numpy as np
from scipy.linalg.blas import ssyrk

from snipar.rdr_ibd import Intervals, MISSING, mask_and_origins, records

PED_FIELDS = ("family_id", "child_id", "mother_id", "father_id", "block_id")
CANONICAL = frozenset("ACGT")


@dataclass
class SNPBlock:
    """Direct allelic dosages, markers by samples, coded 0, 1, 2; NaN or -1 = missing.

    Optional haplotypes have shape (markers, samples, 2) in dosage allele
    coding. Optional transmission_hap has shape (markers, samples), with
    0/1 indexing the child's directly phased copy from its sole typed parent
    and -1 indicating an unsupported parental origin. The origin support
    should be called externally from family information, before the trait fit.
    """

    variant_ids: object
    chrom: object
    pos: object
    dosage: object
    haplotypes: object = None
    transmission_hap: object = None
    cm: object = None
    ref: object = None
    alt: object = None


def _ped_rows(pedigree):
    source = records(pedigree, PED_FIELDS) if isinstance(pedigree, (str, os.PathLike)) else pedigree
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
        with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as f:
            header = f.readline().rstrip("\r\n").split("\t")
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


def _features(dosages, frequencies, roster, typed_copies):
    """Return standardized X/Z marker rows and supported duo-family-locus count."""
    offspring_dosage = dosages[:, roster.child_columns]
    called = offspring_dosage >= 0
    x = np.where(called, offspring_dosage - 2 * frequencies[:, None], 0).astype(np.float32)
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
    supported = 0
    if len(roster.one_parent_families) and typed_copies is not None:
        usable = np.logical_and.reduceat(typed_copies >= 0, roster.one_parent_starts, axis=1)
        parent = dosages[:, roster.parent_columns[roster.one_parent_families, 0]]
        usable &= (parent >= 0) & complete[:, roster.one_parent_families]
        mean_transmission = (
            np.add.reduceat(typed_copies.astype(np.float32), roster.one_parent_starts, axis=1)
            / roster.one_parent_sizes
        )
        correction = np.where(usable, mean_transmission - 0.5 * parent, 0).astype(np.float32)
        z[:, roster.one_parent_children] += correction[:, roster.one_parent_family_for_child]
        supported = int(usable.sum())
    z[~complete[:, roster.family_for_child]] = 0
    scale = np.sqrt(2 * frequencies * (1 - frequencies)).astype(np.float32)[:, None]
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
        if map_key in coordinate_map:
            selected = chrom == chromosome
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


def _snp_catalog(connection, bins_file, maf_ld_file, breaks):
    """Index all streamed variant IDs and any reference annotations on disk."""
    connection.execute("PRAGMA cache_size=-8192")  # KiB
    connection.execute("PRAGMA temp_store=FILE")
    # Entire catalog is temporary and is rebuilt if matrix generation fails.
    connection.execute("PRAGMA journal_mode=OFF")
    connection.execute("CREATE TABLE seen (id TEXT PRIMARY KEY) WITHOUT ROWID")
    if not bins_file and not maf_ld_file:
        return []
    connection.execute("CREATE TABLE annotation (id TEXT PRIMARY KEY, label TEXT) WITHOUT ROWID")
    try:
        if bins_file:
            data = ((r["variant_id"], r["bin"]) for r in records(bins_file, ["variant_id", "bin"]))
            connection.executemany("INSERT INTO annotation VALUES (?, ?)", data)
        else:
            edges = _maf_breaks(breaks)
            connection.execute(
                "CREATE TABLE reference (id TEXT PRIMARY KEY, band INTEGER, ld REAL) WITHOUT ROWID"
            )

            def reference_rows():
                for row in records(maf_ld_file, ["variant_id", "maf", "ld_score"]):
                    maf, ld = float(row["maf"]), float(row["ld_score"])
                    if not (0 <= maf <= 0.5 and math.isfinite(ld) and ld >= 0):
                        raise ValueError("invalid MAF/LD reference annotation")
                    yield row["variant_id"], bisect_right(edges, maf) + 1, ld

            connection.executemany("INSERT INTO reference VALUES (?, ?, ?)", reference_rows())
            connection.execute("CREATE INDEX reference_order ON reference (band, ld)")
            sizes = list(connection.execute("SELECT band, count(*) FROM reference GROUP BY band"))
            for band, size in sizes:
                # Read one or two middle ordered values; median ties enter LD-low.
                middle = connection.execute(
                    "SELECT ld FROM reference WHERE band=? ORDER BY ld LIMIT ? OFFSET ?",
                    (band, 2 - size % 2, (size - 1) // 2),
                )
                median = np.mean([row[0] for row in middle])
                connection.execute(
                    "INSERT INTO annotation SELECT id, CASE WHEN ld <= ? THEN ? ELSE ? END "
                    "FROM reference WHERE band=?",
                    (median, f"maf{band}_ld_low", f"maf{band}_ld_high", band),
                )
            connection.execute("DROP TABLE reference")
    except sqlite3.IntegrityError as exc:
        raise ValueError("duplicate variant ID in SNP reference annotation") from exc
    return [
        row[0] for row in connection.execute("SELECT DISTINCT label FROM annotation ORDER BY label")
    ]


def _labels_from_catalog(connection, ids):
    lookup = {}
    # Older SQLite installations allow 999 bound parameters per statement.
    for start in range(0, len(ids), 900):
        chunk = ids[start : start + 900].tolist()
        placeholders = ",".join("?" for _ in chunk)
        lookup.update(
            connection.execute(
                f"SELECT id, label FROM annotation WHERE id IN ({placeholders})", chunk
            )
        )
    return np.asarray([lookup.get(marker, "") for marker in ids])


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
    maf_breaks=(0.01, 0.10),
    origins=None,
    coordinate_map=None,
    mask=None,
    min_maf=0.05,
    min_call_rate=0.99,
):
    """Write per-bin K and Q from an iterator of SNPBlock objects.

    Frequencies and call rates use all supplied sample columns. The optional
    genotyped ID set restricts family availability. A bin mapping selects only
    its named variants, otherwise all QC-passing variants enter the 'common'
    bin (including lower-frequency variants if min_maf is reduced). Alleles
    are centered at 2p. Missing allele counts contribute zero to K after
    centering. Both kernels use an equal per-marker weight within the bin.
    Optional mask is a native callable-interval TSV (chrom, start_cm, end_cm).
    Use bins_file or maf_ld_file to stream large reference annotations to a
    temporary SQLite index. The Python variant_bins mapping is in memory.
    """
    if not 0 <= min_maf <= 0.5 or not 0 <= min_call_rate <= 1:
        raise ValueError("invalid MAF or call rate")
    out = Path(out)
    if out.exists():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    roster = FamilyRoster(sample_ids, pedigree, genotyped)
    n = len(roster.ids)
    mask_ranges = {}
    if mask is not None:
        intervals, _, _ = mask_and_origins(mask, None)
        for chromosome, items in intervals.items():
            starts, ends, _ = zip(*items.ranges)
            mask_ranges[str(chromosome).removeprefix("chr")] = (
                np.asarray(starts),
                np.asarray(ends),
            )
    origin = OriginCalls(origins) if isinstance(origins, (str, os.PathLike)) else origins
    if sum(item is not None for item in (variant_bins, bins_file, maf_ld_file)) > 1:
        raise ValueError("supply only one variant bin assignment")
    with tempfile.TemporaryDirectory(dir=out.parent) as td, closing(
        sqlite3.connect(Path(td) / "markers.sqlite")
    ) as catalog:
        indexed_names = _snp_catalog(catalog, bins_file, maf_ld_file, maf_breaks)
        if bins_file or maf_ld_file:
            names = indexed_names
        else:
            names = sorted(set(variant_bins.values())) if variant_bins is not None else ["common"]
        if not names or not all(_valid_name(v) for v in names):
            raise ValueError("invalid SNP-group names")
        stage = Path(td) / "cache"
        stage.mkdir()
        mats = {}
        counts = Counter()
        support = Counter()
        read = 0
        qc = Counter()
        for b in blocks:
            d = _dosages(b.dosage)
            ids = np.asarray(b.variant_ids, dtype=str)
            chrom = np.asarray(b.chrom, dtype=str)
            pos = np.asarray(b.pos)
            m = len(d)
            if d.shape[1] != len(roster.samples) or any(
                arr.shape != (m,) for arr in (ids, chrom, pos)
            ):
                raise ValueError("marker or sample dimensions disagree")
            try:
                catalog.executemany("INSERT INTO seen VALUES (?)", ((v,) for v in ids.tolist()))
            except sqlite3.IntegrityError as exc:
                raise ValueError("duplicate input variant IDs") from exc
            read += m
            valid = d >= 0
            nc = valid.sum(axis=1)
            freq = np.where(valid, d, 0).sum(axis=1) / (2 * np.maximum(nc, 1))
            keep = (
                (nc >= min_call_rate * d.shape[1])
                & (freq > 0)
                & (freq < 1)
                & (np.minimum(freq, 1 - freq) >= min_maf)
            )
            if bins_file or maf_ld_file:
                bin_ids = _labels_from_catalog(catalog, ids)
            elif variant_bins is not None:
                bin_ids = np.asarray([variant_bins.get(v, "") for v in ids])
            else:
                bin_ids = np.repeat("common", m)
            qc["failed_call_rate_or_maf"] += int((~keep).sum())
            if mask is not None:
                coordinates = _cm_positions(b, chrom, pos, coordinate_map)
                callable_sites = _mask_sites(chrom, coordinates, mask_ranges)
                qc["outside_mask_after_qc"] += int(np.count_nonzero(keep & ~callable_sites))
                keep &= callable_sites
            qc["unassigned_after_qc"] += int(np.count_nonzero(keep & (bin_ids == "")))
            tc = _typed_copies(b, d, roster, origin, chrom, pos, coordinate_map)
            for name in np.unique(bin_ids[keep]):
                if not name:
                    continue
                sel = keep & (bin_ids == name)
                if name not in mats:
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
                x, z, contrib = _features(
                    d[sel], freq[sel].astype(np.float32), roster, None if tc is None else tc[sel]
                )
                for v, cache in zip((x, z), mats[name]):
                    updated = ssyrk(
                        1.0, np.ascontiguousarray(v).T, beta=1.0, c=cache, lower=1, overwrite_c=1
                    )
                    if not np.shares_memory(updated, cache):
                        raise RuntimeError("BLAS accumulator copied unexpectedly")
                counts[name] += int(sel.sum())
                support[name] += contrib
        if any(not counts[name] for name in names):
            raise ValueError("a requested SNP group has no retained variants")
        descriptors = []
        for name in names:
            for values in mats[name]:
                _normalize_symmetric(values, counts[name])
            descriptors.append(
                dict(
                    name=name,
                    K=f"{name}/K.npy",
                    Q=f"{name}/Q.npy",
                    markers=counts[name],
                    supported_duo_family_loci=support[name],
                )
            )
        for path, value in [
            ("ids", roster.ids),
            ("families", roster.family),
            ("blocks", roster.block),
        ]:
            np.save(stage / (path + ".npy"), value)
        with (stage / "pedigree.tsv").open("w") as f:
            w = csv.DictWriter(f, fieldnames=PED_FIELDS, delimiter="\t")
            w.writeheader()
            w.writerows(roster.rows)
        with (stage / "excluded_families.tsv").open("w") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(("family1", "family2"))
            w.writerows(roster.exclusions)
        manifest = dict(
            format="snipar-snp-grm-v1",
            ids="ids.npy",
            families="families.npy",
            blocks="blocks.npy",
            pedigree="pedigree.tsv",
            excluded_families="excluded_families.tsv",
            bins=descriptors,
            dependency_block_conflicts=roster.dependency_block_conflicts,
            samples=len(sample_ids),
            children=n,
            variants_read=read,
            min_maf=min_maf,
            min_call_rate=min_call_rate,
            callable_mask_applied=mask is not None,
            qc=dict(qc),
            scale="mean per-SNP allele-variance standardized",
        )
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        os.rename(stage, out)
    return manifest


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith((".gz", ".bgz")) else open(path)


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


def _bfile(prefix, block_size):
    from bed_reader import open_bed

    prefix = str(prefix)
    with open(prefix + ".fam") as f:
        samples = [line.split()[1] for line in f]

    def stream():
        with open_bed(prefix + ".bed", count_A1=True) as bed, open(prefix + ".bim") as f:
            if bed.iid_count != len(samples):
                raise ValueError("BED/FAM sample counts differ")
            rows = []
            ix = []

            def get():
                c, ids, cm, pos, a1, a2 = zip(*rows)
                v = bed.read(index=(slice(None), np.asarray(ix)), dtype="float32", num_threads=1)
                return SNPBlock(
                    ids, c, np.asarray(pos, int), v.T, cm=np.asarray(cm, float), ref=a2, alt=a1
                )

            for j, line in enumerate(f):
                q = line.split()
                if len(q) != 6:
                    raise ValueError("invalid BIM line")
                c, vid, cm, pos, a1, a2 = q
                c = c.removeprefix("chr")
                a1 = a1.upper()
                a2 = a2.upper()
                if c not in AUTOSOMES or a1 not in CANONICAL or a2 not in CANONICAL or a1 == a2:
                    continue
                if vid in (".", ""):
                    vid = f"{c}:{pos}:{a2}:{a1}"
                rows.append((c, vid, cm, pos, a1, a2))
                ix.append(j)
                if len(rows) == block_size:
                    yield get()
                    rows = []
                    ix = []
            if rows:
                yield get()

    return samples, stream()


AUTOSOMES = {str(c) for c in range(1, 23)}


def _vcf_samples(path):
    with _open(path) as f:
        for line in f:
            if line.startswith("#CHROM\t"):
                ids = line.rstrip("\r\n").split("\t")[9:]
                if not ids or len(set(ids)) != len(ids):
                    raise ValueError("missing or duplicate VCF sample IDs")
                return ids
    raise ValueError("VCF lacks #CHROM header")


def _vcf_calls(payload, fmt, n):
    gt_ix = fmt.split(b":").index(b"GT")
    payload = payload.rstrip(b"\r\n")
    if fmt == b"GT" and len(payload) == 4 * n - 1:
        v = np.frombuffer(payload, np.uint8)
        a = v[::4].astype(np.int8) - 48
        b = v[2::4].astype(np.int8) - 48
        sep = v[1::4]
        invalid = (
            ((a < 0) & (a != -2))
            | ((b < 0) & (b != -2))
            | (a > 1)
            | (b > 1)
            | ((sep != 47) & (sep != 124))
        )
        if np.any(invalid) or np.any(v[3::4] != 9):
            raise ValueError("expected biallelic diploid GT")
        seen = (a >= 0) & (b >= 0)
        phased = seen & (sep == ord("|"))
        copies = np.stack((a, b), axis=1)
        copies[~phased] = -1
        return np.where(seen, a + b, -1), copies
    parts = payload.split(b"\t")
    if len(parts) != n:
        raise ValueError("VCF genotype column count differs from header")
    alleles = np.full((n, 2), -1, np.int8)
    ds = np.full(n, -1, np.int8)
    for j, g in enumerate(parts):
        bits = g.split(b":")
        if bits == [b"."]:
            continue
        if len(bits) <= gt_ix:
            raise ValueError("VCF FORMAT subset lacks GT")
        code = bits[gt_ix]
        if code == b".":
            continue
        vals = re.split(rb"[|/]", code)
        if len(vals) != 2 or any(z not in (b"0", b"1", b".") for z in vals):
            raise ValueError("expected biallelic diploid GT")
        if b"." in vals:
            continue
        a, b = map(int, vals)
        ds[j] = a + b
        if b"|" in code:
            alleles[j] = (a, b)
    return ds, alleles


def _vcfs(paths, block_size):
    paths = list(map(Path, paths))
    samples = _vcf_samples(paths[0])

    def stream():
        for path in paths:
            roster = _vcf_samples(path)
            if set(roster) != set(samples):
                raise ValueError("VCF files have different sample sets")
            look = {s: j for j, s in enumerate(roster)}
            perm = None if samples == roster else np.array([look[s] for s in samples])
            acc = []

            def form():
                v, c, p, d, h, r, a = zip(*acc)
                return SNPBlock(v, c, p, np.stack(d), np.stack(h), ref=r, alt=a)

            opener = gzip.open if str(path).endswith((".gz", ".bgz")) else open
            with opener(path, "rb") as f:
                for line in f:
                    if line.startswith(b"#"):
                        continue
                    ff = line.split(b"\t", 9)
                    if len(ff) != 10:
                        raise ValueError("invalid VCF record")
                    chrom = ff[0].decode().removeprefix("chr")
                    ref, alt = (v.decode().upper() for v in ff[3:5])
                    if (
                        chrom not in AUTOSOMES
                        or ff[6] not in (b".", b"PASS")
                        or ref not in CANONICAL
                        or alt not in CANONICAL
                        or ref == alt
                    ):
                        continue
                    d, h = _vcf_calls(ff[9], ff[8], len(samples))
                    if perm is not None:
                        d = d[perm]
                        h = h[perm]
                    pos = int(ff[1])
                    vid = ff[2].decode()
                    if vid == ".":
                        vid = f"{chrom}:{pos}:{ref}:{alt}"
                    acc.append((vid, chrom, pos, d, h, ref, alt))
                    if len(acc) == block_size:
                        yield form()
                        acc = []
                if acc:
                    yield form()

    return samples, stream()


def _attach_phase(blocks, roster, phase_ids, phase_blocks):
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
                yield key, p.ref[j], p.alt[j], p.haplotypes[j], p.dosage[j]

    refs = sites()
    ph = next(refs, None)
    previous = None
    for b in blocks:
        hp = np.full((*b.dosage.shape, 2), -1, np.int8)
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
        b.haplotypes = hp
        yield b


def _read_map(path):
    if not path:
        return None
    bychrom = defaultdict(list)
    with _open(path) as f:
        for l in f:
            if not l.strip():
                continue
            chrom, _, cm, bp = l.split()
            bychrom[chrom.removeprefix("chr")].append((int(bp), float(cm)))
    result = {}
    for chrom, items in bychrom.items():
        bp, cm = (np.asarray(x) for x in zip(*sorted(items)))
        if (
            len(bp) < 2
            or np.any(np.diff(bp) <= 0)
            or np.any(~np.isfinite(cm))
            or np.any(np.diff(cm) < 0)
            or cm[-1] <= cm[0]
        ):
            raise ValueError(f"Invalid cM map for chromosome {chrom}")
        result[chrom] = (bp, cm)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, prog="snipar-rdr snp-grm")
    fmt = parser.add_mutually_exclusive_group(required=True)
    fmt.add_argument("--bfile", help="PLINK BED/BIM/FAM prefix with directly measured hard calls")
    fmt.add_argument(
        "--vcf",
        nargs="+",
        help="Direct GT VCFs (.vcf or .vcf.gz); PASS/dot autosomal biallelic SNPs, unique IDs, same sample roster",
    )
    parser.add_argument(
        "--pedigree",
        required=True,
        help="Native five-column TSV with all genotyped siblings, measured or unmeasured",
    )
    parser.add_argument(
        "--genotyped", help="Optional native one-column id TSV limiting family availability"
    )
    parser.add_argument(
        "--phase-vcf",
        nargs="+",
        help="Optional separate family-phased scaffold in the same reference orientation; genomically sorted",
    )
    parser.add_argument(
        "--origins",
        help="Observed child,parent origin TSV: child_id, parent_id, chrom, start_bp/end_bp or start_cm/end_cm, hap (0/1)",
    )
    parser.add_argument(
        "--map",
        help="PLINK genetic map: chromosome, marker, cM, bp; required for cM origin intervals",
    )
    parser.add_argument(
        "--mask", help="Optional native callable mask for both kernels: chrom, start_cm, end_cm"
    )
    groups = parser.add_mutually_exclusive_group()
    groups.add_argument("--bins", help="TSV variant_id, bin; selects and groups markers")
    groups.add_argument(
        "--maf-ld",
        help="Reference TSV variant_id, maf, ld_score; splits LD at within-MAF-band median",
    )
    parser.add_argument(
        "--maf-breaks",
        type=float,
        nargs="+",
        default=[0.01, 0.10],
        help="Reference MAF boundaries for --maf-ld",
    )
    parser.add_argument(
        "--min-maf",
        type=float,
        default=0.05,
        help="Direct-panel MAF inclusion threshold; lower explicitly for rare bins",
    )
    parser.add_argument("--min-call-rate", type=float, default=0.99)
    parser.add_argument("--block-size", type=int, default=256, help="Markers per BLAS update")
    parser.add_argument(
        "--out", required=True, help="New output directory for full K/Q and pedigree metadata"
    )
    args = parser.parse_args(argv)
    if args.block_size < 1:
        parser.error("--block-size must be positive")
    typed = [r["id"] for r in records(args.genotyped, ["id"])] if args.genotyped else None
    sample, blocks = (
        _bfile(args.bfile, args.block_size) if args.bfile else _vcfs(args.vcf, args.block_size)
    )
    if args.phase_vcf:
        if not args.origins:
            parser.error("--phase-vcf requires --origins")
        phase_ids, phase = _vcfs(args.phase_vcf, args.block_size)
        blocks = _attach_phase(blocks, FamilyRoster(sample, args.pedigree, typed), phase_ids, phase)
    elif args.bfile and args.origins:
        parser.error("origins on unphased BED require a separate --phase-vcf")
    origin = OriginCalls(args.origins) if args.origins else None
    if (args.mask or (origin and origin.unit == "cm")) and not args.map:
        parser.error("cM origin or callable-mask intervals require --map")
    manifest = build_snp_grms(
        blocks,
        sample,
        args.pedigree,
        args.out,
        genotyped=typed,
        bins_file=args.bins,
        maf_ld_file=args.maf_ld,
        maf_breaks=args.maf_breaks,
        origins=origin,
        coordinate_map=_read_map(args.map),
        mask=args.mask,
        min_maf=args.min_maf,
        min_call_rate=args.min_call_rate,
    )
    print(
        f"Built {len(manifest['bins'])} SNP kernel group(s) for {manifest['children']} offspring."
    )


if __name__ == "__main__":
    main()
