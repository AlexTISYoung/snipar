"""Resolve signed between-family IBD by the biological sex of each transmitting parent."""
from collections import defaultdict

from snipar import rdr_inputs

from .rdr_ibd import Intervals, MISSING, hap, interval, records

ORIGIN_COLUMNS = ("q_pp", "q_pm", "q_mp", "q_mm", "q_u")


class FamilyOrigins:
    """All terms in a centered family deviation must use the same origin mask."""
    def __init__(self, kids, mother, father, haplotypes, masks):
        self.parents = {p: s for p, s in ((father, 0), (mother, 1)) if p not in MISSING}
        self.paternal = haplotypes
        self.covered = {}
        for chrom, mask in masks.items():
            pieces = mask.ranges
            for kid in kids:
                calls = haplotypes.get((kid, chrom))
                if not calls:
                    pieces = []
                    break
                pieces = [(x, y, 1) for a, b, _ in pieces for x, y, _ in calls.clips(a, b)]
            self.covered[chrom] = Intervals(pieces)

    def parts(self, person, copy, chrom, lo, hi):
        """Yield biologically labelled intervals; the complement stays unresolved."""
        for a, b, _ in self.covered[chrom].clips(lo, hi):
            if person in self.parents:
                yield a, b, self.parents[person]
            else:
                for x, y, paternal in self.paternal[person, chrom].clips(a, b):
                    yield x, y, int(copy != paternal)


def prepare(pedigree, masks, origins, labels=None, *, typed=None):
    """Align supplied origin evidence to the two local copies used by IBD."""
    direct = defaultdict(list)
    if labels:
        for row in records(labels, ["child_id", "chrom", "start_cm", "end_cm", "paternal_hap"]):
            direct[row["child_id"], row["chrom"]].append((*interval(row), hap(row["paternal_hap"])))
    groups = defaultdict(list)
    parents = {}
    paternal = {}
    for row in rdr_inputs.pedigree_rows(pedigree, typed=typed):
        kid, home = row["child_id"], row["family_id"]
        mother, father = row["mother_id"], row["father_id"]
        parents[home] = mother, father
        groups[home].append(kid)
        for chrom in masks:
            explicit = direct.get((kid, chrom), ())
            intervals = list(explicit)
            for parent, flip in ((father, 0), (mother, 1)):
                calls = origins.get((kid, parent, chrom)) if parent not in MISSING else None
                if calls:
                    intervals.extend((a, b, h ^ flip) for a, b, h in calls.ranges)
                if explicit and parent not in MISSING:
                    prior = calls.ranges if calls else []
                    origins[kid, parent, chrom] = Intervals(
                        prior + [(a, b, h ^ flip) for a, b, h in explicit])
            if intervals:
                paternal[kid, chrom] = Intervals(intervals)
    return {home: FamilyOrigins(kids, *parents[home], paternal, masks) for home, kids in groups.items()}


def score_parts(first, second, person, other, h, k, chrom, lo, hi, reverse):
    """Map each part of one shared interval to its output column and length fraction."""
    lengths = [0.] * 4
    for a, b, s in first.parts(person, h, chrom, lo, hi):
        for x, y, t in second.parts(other, k, chrom, a, b):
            col = 2*t+s if reverse else 2*s+t
            lengths[col] += y-x
    span = hi-lo
    # Both endpoints must be resolved, otherwise the full contribution enters U.
    lengths.append(max(0., span-sum(lengths)))
    return [(i, length/span) for i, length in enumerate(lengths) if length > 0.]


def publish(db, nblocks, tol, qc):
    """Keep signed cancellations and orient columns by family class, then family ID."""
    before = "(f.mode<g.mode OR (f.mode=g.mode AND a.family<b.family))"
    cols = ",".join("x."+key for key in ORIGIN_COLUMNS)
    abs_cols = ",".join("ABS(x."+key+")" for key in ORIGIN_COLUMNS)
    db.execute(f"""CREATE TABLE origin_cross_pairs AS SELECT
            CASE WHEN {before} THEN x.i ELSE x.j END AS i,
            CASE WHEN {before} THEN x.j ELSE x.i END AS j,
            c.channel,x.q,x.r,{cols},
            MIN(a.block_num,b.block_num)*?+MAX(a.block_num,b.block_num) AS edge
        FROM raw.xrel x JOIN people a ON a.person=x.i JOIN people b ON b.person=x.j
        JOIN homes f ON f.f=x.f JOIN homes g ON g.f=x.g
        JOIN categories c ON c.ma=f.mode AND c.mb=g.mode
        WHERE MAX(ABS(x.q),{abs_cols})>? ORDER BY edge,i,j""", (nblocks,tol))
    total, cancelled, discrepancy = db.execute("""
        SELECT COUNT(*), COUNT(CASE WHEN ABS(q)<=? THEN 1 END),
               COALESCE(MAX(ABS(q-(q_pp+q_pm+q_mp+q_mm+q_u))),0)
        FROM origin_cross_pairs""", (tol,)).fetchone()
    if discrepancy > 1e-10:
        raise ValueError("Parent-of-origin channels disagree with pooled transmission IBD")
    qc.update(origin_resolved=True, origin_cross_pairs=total, origin_cancellation_pairs=cancelled,
              origin_max_collapse_error=discrepancy, origin_endpoint_order="sib,duo,trio; then family ID")
