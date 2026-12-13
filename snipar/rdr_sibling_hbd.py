"""Integrate native sibling F and R posteriors on the GRDR analysis mask.

Posterior probabilities of inheriting the same physical homolog are useful
for Mendelian imputation. They are insufficient to recover ancestral sharing
when a parent is inbred or the two parents share a lineage. Use the joint
moments from the family HMM. Never add hap-IBD edges a second time.
"""
import argparse
from collections import defaultdict
import gzip
import hashlib
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

from . import rdr_hbd, rdr_ibd as ibd
from .ibd_semantics import ANCESTRAL, require_quantity


FIELDS = ("id1", "id2", "chrom", "mask_sha256", "span_cm", "F1", "F2", "R")
HEADER = "\t".join(FIELDS) + "\n"


def is_summary(path):
    if not path:
        return False
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as stream:
        fields = stream.readline().strip().split("\t")
        if "PropIBD_cM" in fields:
            raise ValueError("The relatedness report is not mask-matched. Run snipar-rdr sibling-hbd "
                             "on the marker posteriors and pass its output to --sibling-states.")
        return "mask_sha256" in fields


def signature(chrom, mask):
    return (rdr_hbd.mask_signature({chrom: mask}), sum(b - a for a, b, _ in mask.ranges))


def marker_weights(cm, mask):
    """Proportion of the callable chromosome closest to each marker in cM."""
    cm = np.asarray(cm, dtype=float)
    if (
        cm.ndim != 1
        or len(cm) < 2
        or not np.isfinite(cm).all()
        or np.any(np.diff(cm) < 0)
        or cm[0] >= cm[-1]
    ):
        raise ValueError("Expected a nondecreasing genetic map with positive span")
    lo, hi = np.array([(x, y) for x, y, _ in mask.ranges], dtype=float).T
    if lo[0] < cm[0] - 1.0e-8 or hi[-1] > cm[-1] + 1.0e-8:
        raise ValueError(
            "Callable mask extends beyond sibling markers. Intersect all sources' support first."
        )
    # Evaluate cumulative mask length at the midpoints, including across gaps.
    mid = (cm[1:] + cm[:-1]) * 0.5
    j = np.searchsorted(lo, mid, side="left")
    widths = hi - lo
    sums = np.r_[0.0, np.cumsum(widths)]
    partial = sums[j] - np.where(j > 0, np.maximum(0.0, hi[j - 1] - mid), 0.0)
    result = np.diff(np.r_[0.0, partial, sums[-1]]) / sums[-1]
    if np.any(result < -1.0e-9):
        raise ValueError("Invalid sibling marker or mask order")
    return np.maximum(result, 0.0)


def _chrom(label):
    if isinstance(label, bytes):
        label = label.decode()
    return str(label).lower().removeprefix("chr").lstrip("0")


def _paths(posteriors, masks):
    if isinstance(posteriors, (str, Path)):
        posteriors = [posteriors]
    for value in posteriors:
        if "@" in str(value):
            for ch in masks:
                yield str(value).replace("@", _chrom(ch))
        else:
            yield value


def validate(f, g, r):
    # R exceeds one only if both siblings carry two copies of the
    # same lineage. This gives a stronger bound on posterior averages
    # than the positive-semidefinite bound on their two-by-two block.
    if not (0 <= f <= 1 and 0 <= g <= 1 and 0 <= r <= 2 and r <= 1 + min(f, g) + 1.e-6):
        raise ValueError("Invalid posterior sibling F or R")


def summarize(posteriors, mask, out, *, allow_empty=False):
    """Write one signed-mask record per dyad and chromosome in bounded memory."""
    masks, _, _ = ibd.mask_and_origins(mask, None)
    by_name = {_chrom(ch): ch for ch in masks}
    if len(by_name) != len(masks):
        raise ValueError("Ambiguous contig names in GRDR mask")
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(out).endswith(".gz") else open
    bits = {ch: 1 << i for i, ch in enumerate(masks)}
    covered = defaultdict(int)
    records = 0
    with TemporaryDirectory(prefix=".snipar-hbd-", dir=out.parent) as temp:
        shard = Path(temp) / out.name
        with opener(shard, "wt") as dest:
            dest.write(HEADER)
            for filename in _paths(posteriors, masks):
                with h5py.File(filename, "r") as h:
                    chrom = by_name.get(_chrom(h.attrs.get("chromosome", "")))
                    if chrom is None:
                        raise ValueError(f"Missing or unexpected chromosome in {filename}")
                    if (
                        "hbd/sharing" not in h
                        or h["hbd"].attrs.get("version") != 1
                        or h["hbd/sharing"].attrs.get("columns") != "F1 F2 R"
                    ):
                        raise ValueError("Run ibd.py --hbd --posterior to supply native sibling F and R")
                    sha, span = signature(chrom, masks[chrom])
                    w = marker_weights(h["genetic_map_cm"][:], masks[chrom])
                    pairs = h["pairs"].asstr()[:]
                    shares = h["hbd/sharing"]
                    require_quantity(shares, ANCESTRAL)
                    if pairs.shape != (len(pairs), 2) or shares.shape != (len(pairs), len(w), 3):
                        raise ValueError("HBD posterior and sibling marker grid disagree")
                    for j, (a, b) in enumerate(pairs):
                        pair = tuple(sorted((a, b)))
                        if a in ibd.MISSING or b in ibd.MISSING or a == b or covered[pair] & bits[chrom]:
                            raise ValueError(f"Invalid or duplicate sibling pair {a} {b}")
                        covered[pair] |= bits[chrom]
                        x = shares[j]
                        if (
                            not np.isfinite(x).all()
                            or x.min() < 0.0
                            or x[:, :2].max() > 1.0
                            or x[:, 2].max() > 2.0
                            or np.any(x[:, 2] > 1.0 + np.minimum(x[:, 0], x[:, 1]) + 1.e-6)
                        ):
                            raise ValueError("Invalid marker-specific sibling F or R")
                        f, g, r = np.clip(np.einsum("i,ij->j", w, x), 0.0, [1.0, 1.0, 2.0])
                        validate(f, g, r)
                        print(
                            a,
                            b,
                            chrom,
                            sha,
                            format(span, ".17g"),
                            format(f, ".17g"),
                            format(g, ".17g"),
                            format(r, ".17g"),
                            file=dest,
                            sep="\t",
                        )
                        records += 1
        if (not records and not allow_empty) or any(
            value != 2 ** len(masks) - 1 for value in covered.values()
        ):
            raise ValueError("Supply sibling HBD posteriors for every chromosome in the common mask")
        os.link(shard, out)
    return records


def integrate(path, idx, homes, groups, masks, frac, genome, sharing):
    """Replace both sibling R and individual F, preserving other participants' F."""
    digest = hashlib.sha256()
    specs = {ch: (1 << j, *signature(ch, mask)) for j, (ch, mask) in enumerate(masks.items())}
    covered = defaultdict(int)
    totals = defaultdict(float)
    for row in ibd.records(path, FIELDS, digest):
        a, b, ch = row["id1"], row["id2"], row["chrom"]
        if a == b or a not in idx or b not in idx or homes[a] != homes[b]:
            raise ValueError(f"Unverified full-sibling pair in posterior summary: {a}, {b}")
        if ch not in specs:
            raise ValueError(f"Unexpected sibling chromosome: {ch}")
        bit, sha, span = specs[ch]
        if row["mask_sha256"] != sha or not math.isclose(ibd.num(row["span_cm"]), span, rel_tol=1.0e-10):
            raise ValueError("Posterior sibling summary and design must use the same mask")
        key = tuple(sorted((idx[a], idx[b])))
        if covered[key] & bit:
            raise ValueError(f"Duplicate sibling posterior for {a}, {b} on {ch}")
        covered[key] |= bit
        f, g, r = (ibd.num(row[k]) for k in ("F1", "F2", "R"))
        validate(f, g, r)
        weight = span / genome
        totals[idx[a]] += f * weight
        totals[idx[b]] += g * weight
        sharing[key][0] += r * weight
        sharing[key][1] = None
    required = sum(len(k) * (len(k) - 1) // 2 for k in groups.values())
    if len(covered) != required or any(x != 2 ** len(masks) - 1 for x in covered.values()):
        raise ValueError("Missing sibling posterior dyad or chromosome in --sibling-states")
    # A joint family fit gives identical F for a child across all dyads.
    # In larger families average the pairwise F estimates for one GRM diagonal.
    for kids in groups.values():
        if len(kids) > 1:
            for i in kids:
                frac[i] = min(1.0, totals[i] / (len(kids) - 1))
    return dict(
        sibling_ibd_source="snipar_hbd",
        sibling_relatedness=ANCESTRAL,
        sibling_states_signature=digest.hexdigest(),
        sibling_pair_cm=required * genome,
        sibling_native_pair_cm=required * genome,
        sibling_hbd_people=len(totals),
        sibling_hbd_pairwise_families=sum(len(x) > 4 for x in groups.values()),
    )


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="snipar-rdr sibling-hbd",
        description="Integrate ibd.py --hbd --posterior F and R over the GRDR callable mask.",
    )
    parser.add_argument(
        "--posterior",
        nargs="+",
        required=True,
        help="HDF5 files including all pair batches. Use @ for chromosome number",
    )
    parser.add_argument("--mask", required=True, help="Common analysis mask with chrom, start_cm, end_cm")
    parser.add_argument("--out", required=True, help="New TSV or TSV.gz for design --sibling-states")
    args = parser.parse_args(argv)
    n = summarize(args.posterior, args.mask, args.out)
    print(f"Wrote {n:,} sibling pair-chromosome records")


if __name__ == "__main__":
    main()
