"""Recover the average of distinct parental copies observed in full siblings.

This optional calculation has no allele-frequency model. It never supplies
a numerical genotype for a homolog that no sibling received. Use the
response against observed offspring relatedness, even when every recovered
state is correct. The set of transmitted copies can change along a chromosome.
"""
from collections import Counter, defaultdict
import hashlib
from itertools import combinations, groupby
from pathlib import Path
import sqlite3
import tempfile

import numpy as np

from . import rdr_ibd as ibd


def reference(k, states):
    """Return (least sharing, weights) or None for incompatible pairwise calls.

    At an outbred locus each child occupies a vertex of the square of
    parental transmissions. Pairwise IBD equals two minus Hamming distance.
    Choose the first IBD0 pair in child order, or average each of two IBD2
    groups equally when only one side segregates. The family IDs impose
    a fixed order independent of transmissions. k counts genotyped children.
    """
    if k < 2 or len(states) != k * (k - 1) // 2:
        raise ValueError("Expected one IBD state for each unordered sibling pair")
    labels = [0] * k
    pivot = None
    for j in range(1, k):
        s = states[0, j]
        if s not in (0, 1, 2):
            return None
        if s == 0:
            labels[j] = 3
        elif s == 1:
            if pivot is None:
                pivot = j
                labels[j] = 1
            else:
                labels[j] = 1 if states[pivot, j] == 2 else 2
    first = None
    for i, j in combinations(range(k), 2):
        x = labels[i] ^ labels[j]
        s = 2 - (x & 1) - (x >> 1)
        if states[i, j] != s:
            return None
        if first is None and s == 0:
            first = i, j
    if first is not None:
        return 0, tuple(0.5 if j in first else 0.0 for j in range(k))
    sizes = Counter(labels)
    if len(sizes) == 1:
        return 2, (1.0 / k,) * k
    return 1, tuple(0.5 / sizes[label] for label in labels)


def _schedule(n, rows, mask, hbd, qc):
    events = defaultdict(list)
    for i, j, lo, hi, s in rows:
        events[lo].append((1, (i, j), s))
        events[hi].append((-1, (i, j), s))
    for tracts in hbd:
        for lo, hi, _ in tracts.ranges:
            events[lo].append((1, None, 0))
            events[hi].append((-1, None, 0))
    for lo, hi, _ in mask.ranges:
        events[lo].append((1, None, 1))
        events[hi].append((-1, None, 1))
    active = {}
    depth = [0, 0]
    pieces = []
    previous = None
    for end, changes in sorted(events.items()):
        if previous is not None and depth[1] > 0:
            span = end - previous
            ref = None
            if depth[0] > 0:
                status = "hbd"
            elif len(active) != n * (n - 1) // 2:
                status = "gap"
            else:
                ref = reference(n, active)
                status = "conflict" if ref is None else "ibd" + str(ref[0])
            qc[status + "_family_cm"] += span
            if ref is not None and ref[0] < 2 and any(abs(x - 1 / n) > 1.0e-12 for x in ref[1]):
                pieces.append((previous, end, ref[1]))
                qc["changed_family_cm"] += span
        # Endpoints are half open. Close all intervals before opening new ones.
        for d, key, s in sorted(changes, key=lambda v: v[0]):
            if key is None:
                depth[s] += d
            elif d < 0:
                del active[key]
            elif key in active:
                raise ValueError("Overlapping calls for one sibling pair")
            else:
                active[key] = s
        previous = end
    return ibd.Intervals(pieces)


def schedules(path, families, masks, hbd_path=None, *, tmpdir=None):
    """Read unordered states with bounded scratch space, one family at a time.

    families maps family name to children in the required output order.
    Ambiguous calls, gaps and HBD revert to ordinary sibling centering.
    The design command also checks complete state coverage independently.
    """
    if not path:
        raise ValueError("--copy-reference requires --sibling-states")
    by_id = {}
    groups = []
    for name, kids in families.items():
        if len(kids) < 3:
            continue
        if len(set(kids)) != len(kids) or any(k in by_id for k in kids):
            raise ValueError("A child belongs to more than one sibship")
        permutation = tuple(sorted(range(len(kids)), key=lambda j: kids[j]))
        for r, j in enumerate(permutation):
            by_id[kids[j]] = (len(groups), r)
        groups.append((name, tuple(kids), permutation))
    qc = Counter(eligible_families=len(groups), changed_family_cm=0.0)
    norm = {str(c).removeprefix("chr"): c for c in masks}
    if len(norm) != len(masks):
        raise ValueError("Ambiguous chromosome labels in the callable mask")
    hbd = defaultdict(list)
    if hbd_path:
        for row in ibd.records(hbd_path, ["id", "chrom", "start_cm", "end_cm"]):
            c = norm.get(row["chrom"].removeprefix("chr"))
            who = by_id.get(row["id"])
            if c is not None and who is not None:
                hbd[who[0], c].append((*ibd.interval(row), 1))
    digest = hashlib.sha256()

    def entries():
        keys = ["id1", "id2", "chrom", "start_cm", "end_cm", "state"]
        for row in ibd.records(path, keys, digest):
            c = norm.get(row["chrom"].removeprefix("chr"))
            if c is None:
                continue
            x, y = (by_id.get(row[key]) for key in ("id1", "id2"))
            if x is None and y is None:
                continue
            if x is None or y is None or x[0] != y[0] or x == y:
                raise ValueError("Sibling state does not match the nuclear family")
            i, j = sorted([x[1], y[1]])
            if row["state"] not in ("0", "1", "2"):
                raise ValueError("Expected sibling IBD state 0, 1 or 2")
            yield x[0], c, i, j, *ibd.interval(row), int(row["state"])

    tracks = defaultdict(dict)
    with tempfile.TemporaryDirectory(dir=tmpdir, prefix="rdr-copy-") as folder:
        db = sqlite3.connect(Path(folder) / "track.sqlite")
        try:
            db.execute(
                "CREATE TABLE calls(f INTEGER, c TEXT, i INTEGER, j INTEGER, a REAL, b REAL, s INTEGER)"
            )
            db.executemany("INSERT INTO calls VALUES(?,?,?,?,?,?,?)", entries())
            query = db.execute("SELECT * FROM calls ORDER BY f,c,i,j,a")
            order = iter(groupby(query, key=lambda r: r[:2]))
            pair, part = next(order, (None, None))
            for f, (name, kids, perm) in enumerate(groups):
                inverse = np.argsort(perm)
                for c, mask in sorted(masks.items()):
                    use = pair == (f, c)
                    rows = (t[2:] for t in part) if use else iter(())
                    auto = [ibd.Intervals(hbd[f, c])] if (f, c) in hbd else []
                    profile = _schedule(len(kids), rows, mask, auto, qc)
                    if profile.ranges:
                        tracks[name][c] = ibd.Intervals(
                            (a, b, tuple(w[p] for p in inverse)) for a, b, w in profile.ranges
                        )
                    if use:
                        pair, part = next(order, (None, None))
            if pair is not None:
                raise ValueError("A chromosome in the sibling track is missing from the mask")
        finally:
            db.close()
    result = dict(qc)
    result.update(
        rule="distinct",
        families_changed=len(tracks),
        states_sha256=digest.hexdigest(),
        hbd_provided=bool(hbd_path),
    )
    return dict(tracks), result


def configure(families, args, masks, qc):
    if not getattr(args, "copy_reference", False):
        return
    eligible = {f.name: f.kids for f in families if len(f.known) < 2}
    tracks, summary = schedules(
        getattr(args, "sibling_states", None),
        eligible,
        masks,
        getattr(args, "hbd", None),
        tmpdir=getattr(args, "tmpdir", None),
    )
    for f in families:
        f.copy_reference = tracks.get(f.name, {})
    qc["copy_reference"] = summary


class MarkerReferences:
    """Apply the interval reference on each untyped side of a marker matrix."""

    def __init__(self, roster, states, masks, hbd=None, *, tmpdir=None):
        if not masks:
            raise ValueError("Provide a common --mask when using --copy-reference")
        eligible, index = {}, {}
        for f, (i, k) in enumerate(zip(roster.family_starts, roster.family_sizes)):
            if k >= 3 and roster.typed_parent_counts[f] < 2:
                name = str(roster.family[i])
                index[name] = f
                eligible[name] = tuple(roster.ids[i : i + k])
        tracks, self.qc = schedules(states, eligible, masks, hbd, tmpdir=tmpdir)
        self.qc["marker_family_references"] = 0
        self.chromosomes = defaultdict(list)
        duo = {f: j for j, f in enumerate(roster.one_parent_families)}
        for name, d in tracks.items():
            f = index[name]
            n = roster.family_sizes[f]
            i = roster.family_starts[f]
            for c, track in d.items():
                lo, hi, w = zip(*track.ranges)
                self.chromosomes[str(c).removeprefix("chr")].append(
                    (f, slice(i, i + n), duo.get(f), np.array(lo), np.array(hi), np.asarray(w) - 1.0 / n)
                )

    def adjust(self, roster, z, offspring, complete, typed, usable, use_het, chrom, pos):
        """Add old minus new reference to every sibling.

        When a typed-side transmission is supported, subtract just the
        change on the *other* side. The optional heterozygosity-only score
        uses the ordinary child mean on its prespecified marker panel.
        """
        for c in np.unique(chrom):
            seq = self.chromosomes[str(c).removeprefix("chr")]
            if not seq:
                continue
            rows = np.flatnonzero(chrom == c)
            for f, sl, j, lo, hi, change in seq:
                loc = pos[rows]
                b = np.searchsorted(lo, loc, side="right") - 1
                keep = (b >= 0) & (loc < hi[b]) & complete[rows, f]
                if j is not None and use_het is not None:
                    keep &= ~use_het[rows]
                r = rows[keep]
                if not len(r):
                    continue
                w = change[b[keep]]
                g = offspring[r, sl].astype(float)
                if j is not None and typed is not None:
                    start = roster.one_parent_starts[j]
                    t = typed[r, start : start + roster.one_parent_sizes[j]]
                    g -= np.where(usable[r, j, None], t, 0.0)
                z[r, sl] -= np.sum(g * w, axis=1)[:, None]
                self.qc["marker_family_references"] += len(r)
