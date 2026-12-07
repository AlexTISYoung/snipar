"""Integrate phased full-sibling sharing on the common RDR genetic map."""
from itertools import groupby
import hashlib

from . import rdr_ibd as ibd


def integrate(con, path, idx, homes, groups, masks, hbd, genome, sharing):
    """Add native states outside either sibling's HBD to the local HBD edge totals.

    The unordered input can contain all chromosomes and dyads. Sort on disk, then
    validate tiling and integrate one chromosome of one dyad at a time. State 0
    requires an explicit call just like states 1 and 2.
    """
    digest = hashlib.sha256()
    fields = ["id1", "id2", "chrom", "start_cm", "end_cm", "state"]

    def rows():
        for row in ibd.records(path, fields, digest):
            a, b, chrom = row["id1"], row["id2"], row["chrom"]
            if a == b or a not in idx or b not in idx or homes[a] != homes[b]:
                raise ValueError(f"Unverified full-sibling pair in state track: {a}, {b}")
            if chrom not in masks or row["state"] not in ("0", "1", "2"):
                raise ValueError(f"Invalid chromosome or sibling IBD state for {a}, {b}")
            left, right = ibd.interval(row)
            i, j = sorted((idx[a], idx[b]))
            yield i, j, chrom, left, right, int(row["state"])

    con.execute("CREATE TABLE native(i INTEGER,j INTEGER,ch TEXT,a REAL,b REAL,s INTEGER)")
    con.executemany("INSERT INTO native VALUES(?,?,?,?,?,?)", rows())
    ordered = con.execute("SELECT i,j,ch,a,b,s FROM native ORDER BY i,j,ch,a")
    pair_count = hbd_pair_count = 0
    hbd_total = 0.
    for (i, j), pair in groupby(ordered, key=lambda r: r[:2]):
        pair_count += 1
        hbd_cm = 0.
        haps, both = 0., 0.
        chromosomes = 0
        for chrom, states in groupby(pair, key=lambda r: r[2]):
            chromosomes += 1
            masked = masks[chrom]
            intervals = iter(masked.ranges)
            required = next(intervals)
            cursor = required[0]
            auto = ibd.Intervals([interval for k in (i, j) if (k, chrom) in hbd
                                  for interval in hbd[k, chrom].ranges])
            previous_end = None
            for _, _, _, a, b, state in states:
                if previous_end is not None and a < previous_end:
                    raise ValueError(f"Overlapping sibling IBD states for pair {i},{j} on {chrom}")
                previous_end = b
                for lo, hi, _ in masked.clips(a, b):
                    if required is None or lo != cursor:
                        raise ValueError(f"Gap in sibling IBD coverage for pair {i},{j} on {chrom}")
                    cursor = hi
                    if hi == required[1]:
                        required = next(intervals, None)
                        if required:
                            cursor = required[0]
                    excluded = sum(y-x for x,y,_ in auto.clips(lo, hi))
                    hbd_cm += excluded
                    usable = hi-lo-excluded
                    haps += state * usable
                    if state == 2:
                        both += usable
            if required is not None:
                raise ValueError(f"Incomplete sibling IBD coverage for pair {i},{j} on {chrom}")
        if chromosomes != len(masks):
            raise ValueError(f"Missing chromosome in sibling IBD for pair {i},{j}")
        value = sharing[i,j]
        value[0] += haps / (2 * genome)
        value[1] += both / genome
        hbd_pair_count += int(hbd_cm > 0)
        hbd_total += hbd_cm
    expected = sum(len(kids)*(len(kids)-1)//2 for kids in groups.values())
    if pair_count != expected:
        raise ValueError(f"Missing sibling IBD dyads: observed {pair_count}, pedigree requires {expected}")
    total = pair_count * genome
    return dict(sibling_ibd_source="snipar_phased",
                sibling_states_signature=digest.hexdigest(),
                sibling_pair_cm=total, sibling_native_pair_cm=total-hbd_total,
                sibling_hbd_pair_cm=hbd_total, sibling_hbd_pair_fraction=hbd_total/total if total else 0.,
                sibling_pairs_with_hbd=hbd_pair_count)
