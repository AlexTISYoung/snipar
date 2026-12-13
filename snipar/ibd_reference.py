"""External marker frequencies and LD weights for sibling IBD.

Matching uses chromosome, physical position and both alleles on the same
strand. A1 is the counted allele. Marker names are for reporting only.
"""
import gzip
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from typing import NamedTuple

import numpy as np

from snipar.resources import get_memory_budget, plan_batches


SMALL_PANEL = 500


def add_options(parser):
    parser.add_argument(
        "--ibd-reference",
        "--ibd-ref",
        metavar="FILE",
        help="Reference CHR BP A1 A2 plus AF (frequency of A1), WEIGHT (inverse LD), or both. "
        "L2 is accepted instead of WEIGHT. Use @ per chromosome. Only matching sites enter IBD.",
    )


def frequency_difference(observed, supplied, markers):
    """Mean absolute frequency difference on the final IBD grid.

    Use observed sibling frequencies computed during packing. Exclude sites
    with no called sibling alleles. Avoid a second full set of marker arrays.
    """
    total = 0.0
    count = 0
    for start in range(0, len(markers), 65536):
        keep = markers[start:start + 65536]
        delta = np.abs(observed[keep] - supplied[keep])
        finite = np.isfinite(delta)
        count += int(finite.sum())
        total += delta[finite].sum(dtype=np.float64)
    return count, (total / count if count else None)


def calibration_rows(rows, pairs, reference):
    """Choose distinct siblings for LD and count independent sibships for QC.

    A connected set of full-sibling pairs supplies one random representative
    when at least 500 sets are available. In smaller samples retain all the
    distinct people (up to 1,000) and recommend an external reference.
    """
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components

    if reference is not None and reference.freq is not None and reference.weight is not None:
        return np.empty(0, dtype=np.intp)
    n = len(rows)
    i, j = np.searchsorted(rows, pairs).T
    graph = csr_matrix((np.ones(len(i), dtype=np.int8), (i, j)), shape=(n, n))
    count, group = connected_components(graph, directed=False)
    sample = np.empty(0, dtype=np.intp)
    if reference is None or reference.weight is None:
        rng = np.random.default_rng(20261128)
        sample = rng.permutation(n)
        if count >= SMALL_PANEL:
            _, chosen = np.unique(group[sample], return_index=True)
            # First occurrence selects the representative. Sample the sets
            # uniformly so that larger sibships are not more likely to enter.
            sample = rng.permutation(sample[chosen])
        sample = np.sort(sample[:1000])
    small_sample_warning(n, len(sample), reference, count)
    return sample


def small_sample_warning(n, ld_n, reference, families=None):
    small = families is not None and families < SMALL_PANEL
    missing = []
    if (small or n < SMALL_PANEL) and (reference is None or reference.freq is None):
        missing.append(f"frequencies from {n} siblings")
    if (small or ld_n < SMALL_PANEL) and (reference is None or reference.weight is None):
        missing.append(f"LD from {ld_n} distinct sampled siblings")
    if missing:
        if families is not None:
            missing.append(f"{families} full-sib groups")
        print(
            "WARNING: Small in-sample IBD calibration (" + ", ".join(missing) + "). "
            "Sharing can be severely underestimated, especially with unphased genotypes. "
            "Use --ibd-reference with frequencies and LD weights from a larger, ancestry-matched "
            "panel of unrelated people. Prepare it with ibd.py --make-reference.",
            file=sys.stderr,
            flush=True,
        )


class MarkerReference(NamedTuple):
    keep: np.ndarray
    freq: np.ndarray | None
    weight: np.ndarray | None


def _chrom(label):
    return str(label).lower().removeprefix("chr").removesuffix(".0").lstrip("0")


def reference_ids(filename):
    if not filename:
        return None
    ids = set()
    opener = gzip.open if str(filename).endswith((".gz", ".bgz")) else open
    with opener(filename, "rt", encoding="utf-8") as src:
        for line in src:
            fields = line.split()
            if not fields:
                continue
            if not ids and fields[-1].lstrip("#").upper() in ("IID", "ID"):
                continue
            if len(fields) not in (1, 2) or fields[-1] in ids:
                raise ValueError("Expected distinct IDs, one per line or FID IID in --reference-keep")
            ids.add(fields[-1])
    if len(ids) < 3:
        raise ValueError("Select at least three unrelated people for a reference panel")
    return ids


def read_reference(filename, chrom, positions, alleles):
    """Resolve reciprocal allele order without guessing strand or rsID aliases."""
    path = str(filename).replace("@", str(chrom))
    opener = gzip.open if path.endswith((".gz", ".bgz")) else open
    keep = np.zeros(len(positions), dtype=bool)
    order = np.argsort(positions, kind="stable")
    bp = np.asarray(positions, dtype=np.int64)[order]
    alleles = np.char.upper(np.asarray(alleles, dtype=str))
    key = _chrom(chrom)
    largest_n = None
    small_n = 0
    with opener(path, "rt", encoding="utf-8") as f:
        columns = f.readline().upper().lstrip("#").split()
        if (
            not {"CHR", "BP", "A1", "A2"} <= set(columns)
            or len(set(columns)) != len(columns)
            or not {"AF", "WEIGHT", "L2"}.intersection(columns)
            or {"WEIGHT", "L2"} <= set(columns)
        ):
            raise ValueError(
                "IBD reference requires CHR BP A1 A2 with AF, WEIGHT (or L2), or both AF and LD"
            )
        col = {name: i for i, name in enumerate(columns)}
        freq = np.full(len(keep), np.nan) if "AF" in col else None
        weight = np.full(len(keep), np.nan) if "WEIGHT" in col or "L2" in col else None
        for line_no, line in enumerate(f, 2):
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) != len(columns):
                raise ValueError(f"Invalid reference field count at line {line_no}")
            if _chrom(fields[col["CHR"]]) != key:
                continue
            pos = int(fields[col["BP"]])
            index = bp.searchsorted(pos)
            if index >= len(bp) or bp[index] != pos:
                continue
            a, b = fields[col["A1"]].upper(), fields[col["A2"]].upper()
            if a == b or not a or not b:
                raise ValueError(f"Invalid reference alleles at {chrom}:{pos}")
            matches = []
            while index < len(bp) and bp[index] == pos:
                j = order[index]
                x, y = alleles[j]
                if (x == a and y == b) or (x == b and y == a):
                    matches.append((j, x == b))
                index += 1
            if not matches:
                continue
            j, flip = matches[0]
            if len(matches) > 1 or keep[j]:
                raise ValueError(f"Duplicate IBD reference match at {chrom}:{pos} for {a}/{b}")
            keep[j] = True
            if "N" in col:
                count = int(fields[col["N"]])
                if count < 1:
                    raise ValueError(f"Invalid reference sample count at {chrom}:{pos}")
                largest_n = max(largest_n or 0, count)
                small_n += int(count < SMALL_PANEL)
            if freq is not None:
                p = float(fields[col["AF"]])
                if not 0.0 <= p <= 1.0:
                    raise ValueError(f"Invalid A1 frequency at {chrom}:{pos}")
                freq[j] = 1 - p if flip else p
            if weight is not None:
                if "L2" in col:
                    ld = float(fields[col["L2"]])
                    if not np.isfinite(ld):
                        raise ValueError(f"Nonfinite L2 at {chrom}:{pos}")
                    weight[j] = 1.0 / max(1.0, ld)
                else:
                    weight[j] = float(fields[col["WEIGHT"]])
                if not 0.0 < weight[j] <= 1.0:
                    raise ValueError(f"IBD reference weights must lie in (0,1] at {chrom}:{pos}")
    if not keep.any():
        raise ValueError(
            f"No reference markers matched chromosome {chrom}. Check build, strand and alleles."
        )
    print(
        f"IBD reference matched {keep.sum():,} of {len(keep):,} input SNPs on chromosome {chrom}. "
        f"Frequencies: {'reference' if freq is not None else 'sample'}. "
        f"LD weights: {'reference' if weight is not None else 'sample'}."
    )
    if 2 * small_n >= keep.sum():
        detail = (
            f"at most {largest_n} people per matching site"
            if largest_n < SMALL_PANEL
            else f"fewer than {SMALL_PANEL} people at {small_n:,} of {keep.sum():,} matched sites"
        )
        print(
            f"WARNING: The external reference has {detail}. "
            "Prefer a larger ancestry-matched reference where available.",
            file=sys.stderr,
            flush=True,
        )
    if not keep.all():
        print(
            f"WARNING: Dropping {(~keep).sum():,} unmatched sites from IBD inference. "
            "Check build, position and allele harmonization.",
            file=sys.stderr,
            flush=True,
        )
    return MarkerReference(keep, freq, weight)


def build_chromosome(source, prefix, chrom, mapfile, selected, min_maf, max_missing, genome_build):
    from .ibd import _ibd_map, _input_chromosome, _workspace
    from .ibd_hbd_io import marker_alleles
    from .ld import compute_ld_scores_packed, pack_ld_hardcalls
    from .observed import allele_stats
    from .utilities import outfile_name

    chrom = _input_chromosome(source, chrom or None)
    if mapfile:
        mapfile = str(mapfile).replace("@", str(chrom))
    bp = np.asarray(source.reader.bp_position if source.bed else source.reader.positions)
    cm = _ibd_map(source, chrom, bp, mapfile, ordered_bim=False, genome_build=genome_build)
    rows = (
        np.arange(len(source.ids))
        if selected is None
        else np.flatnonzero(np.isin(source.ids, list(selected)))
    )
    if len(set(source.ids)) != len(source.ids) or (selected is not None and len(rows) != len(selected)):
        raise ValueError("Reference IDs must be unique and all selected IDs present")
    if len(rows) < 3:
        raise ValueError("Need at least three unrelated reference individuals to compute LD")
    if len(rows) < SMALL_PANEL:
        print(
            f"WARNING: Only {len(rows)} reference people. Prefer a larger matched panel when available.",
            file=sys.stderr,
            flush=True,
        )
    if not len(bp):
        raise ValueError("No markers to build an IBD reference")
    from contextlib import ExitStack

    m = len(bp)
    words = (len(rows) + 63) // 64
    budget = get_memory_budget()
    target = Path(outfile_name(prefix, ".ibd.reference.tsv.gz", chrom))
    with ExitStack() as stack:
        directory = Path(stack.enter_context(TemporaryDirectory(prefix="snipar-ref-")))
        shape = (m, 3, words)
        packed = _workspace(stack, directory, "ld", shape, np.uint64, budget // 3)
        _, width = plan_batches(
            m,
            len(rows) * (3 if source.bed else 32),
            fixed_bytes=source.fixed_bytes + (0 if isinstance(packed, np.memmap) else packed.nbytes),
            memory_limit=budget,
        )
        freq = np.full(m, np.nan)
        observed = np.zeros(m, dtype=np.int64)
        for start in range(0, m, width):
            stop = min(start + width, m)
            variants = np.arange(start, stop)
            g = source.read(rows, variants, require_calls=True)
            allele_count, n = allele_stats(g)
            freq[start:stop] = allele_count / np.maximum(1, 2 * n)
            observed[start:stop] = n
            pack_ld_hardcalls(g, packed[start:stop])
            del g
        markers = np.flatnonzero(
            (freq > min_maf)
            & (freq < 1.0 - min_maf)
            & (observed >= 3)
            & (100 * (len(rows) - observed) <= max_missing * len(rows))
            & np.isfinite(cm)
        )
        markers = markers[np.argsort(bp[markers], kind="stable")]
        if not len(markers) or np.any(np.diff(cm[markers]) < 0):
            raise ValueError("Need retained reference SNPs and a nondecreasing genetic map")
        ld = compute_ld_scores_packed(packed, cm[markers], 1.0, markers)
        weight = 1.0 / np.where(np.isfinite(ld) & (ld > 1.0), ld, 1.0)
        alleles = marker_alleles(source, markers)
        scratch = Path(stack.enter_context(TemporaryDirectory(prefix=".snipar-ref-", dir=target.parent)))
        with gzip.open(scratch / target.name, "wt", compresslevel=3) as out:
            print("CHR", "BP", "SNP", "A1", "A2", "AF", "WEIGHT", "N", sep="\t", file=out)
            seen, previous = set(), None
            for i, j in enumerate(markers):
                if previous != bp[j]:
                    seen.clear()
                    previous = bp[j]
                a, b = alleles[i]
                code = tuple(sorted((a.upper(), b.upper())))
                if a == b or code in seen:
                    raise ValueError(f"Invalid or duplicate reference variant at {chrom}:{bp[j]}")
                seen.add(code)
                print(
                    chrom,
                    int(bp[j]),
                    source.sid[j] or ".",
                    a,
                    b,
                    f"{freq[j]:.17g}",
                    f"{weight[i]:.17g}",
                    observed[j],
                    sep="\t",
                    file=out,
                )
        (scratch / target.name).replace(target)
    print(f"Wrote {len(markers):,} SNPs from {len(rows):,} reference people to {target}")
    return target
