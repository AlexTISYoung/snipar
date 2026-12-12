"""Masked-parent diagnostics for directly observed genotypes.

A heterozygous parent transmits each allele with probability one half.
Conditional on the other parent's genotype, the child is therefore
heterozygous with probability one half. The check requires no phase, allele
frequency model or phenotype. Report aggregates, never drop a family or SNP
because of a deviation in the same meioses used for estimation.
"""
import csv
from collections import defaultdict
import numpy as np


class TransmissionQC:
    """Summarize all complete-parent families with a fixed child per family."""

    columns = (
        "chrom",
        "bin",
        "call_rate",
        "retained_parent",
        "markers",
        "parent_heterozygotes",
        "child_calls",
        "missing_fraction",
        "child_heterozygotes",
        "heterozygote_delta",
        "lower",
        "upper",
        "weighted_delta",
        "weighted_lower",
        "weighted_upper",
        "incompatible",
        "called_trios",
    )
    strata = ("below_0.999", "0.999_to_below_1", "complete")

    def __init__(self, roster):
        families = np.flatnonzero(roster.typed_parent_counts == 2)
        # Choose before the marker stream, even if the selected genotype
        # turns out to be missing. IDs are sorted within each family.
        rng = np.random.default_rng(67123)
        self.child = roster.child_columns[
            np.array(
                [roster.family_starts[f] + rng.integers(roster.family_sizes[f]) for f in families],
                dtype=int,
            )
        ]
        self.parent = roster.parent_columns[families]
        self.totals = defaultdict(lambda: np.zeros(9, dtype=np.float64))
        self.markers = 0

    def add(self, d, chrom, group, called, oriented=None):
        """d is the post-QC matrix of unphased marker rows, -1 for missing."""
        chrom = np.asarray(chrom, dtype=str)
        called = np.asarray(called)
        if d.ndim != 2 or len(d) != len(chrom) or called.shape != (len(d),):
            raise ValueError("Expected one chromosome and call count per variant")
        if oriented is not None:
            oriented = np.asarray(oriented)
        if oriented is not None and (
            np.shape(oriented) != (len(d),) or not np.all((oriented >= 0) & (oriented <= 1))
        ):
            raise ValueError("Expected one external coded frequency per variant")
        self.markers += len(d)
        if not len(self.child):
            return
        n = d.shape[1]
        quality = np.where(called == n, 2, (1000 * called >= 999 * n).astype(int))
        child = d[:, self.child]
        x, y = (d[:, a] for a in self.parent.T)
        parents_ok = (x >= 0) & (y >= 0)
        observed = parents_ok & (child >= 0)
        # Number of transmitted copies cannot exceed the number of
        # parents carrying the allele or be less than the number fixed for it.
        low = (x == 2).astype(np.int8) + (y == 2)
        high = (x >= 1).astype(np.int8) + (y >= 1)
        bad = np.sum(observed & ((child < low) | (child > high)), axis=1)
        trio = observed.sum(axis=1)
        for who, parent in (("mother", x), ("father", y)):
            possible = parents_ok & (parent == 1)
            seen = possible & observed
            used = seen.sum(axis=1)
            het = (seen & (child == 1)).sum(axis=1)
            if oriented is not None:
                weighted = (1 - 2 * oriented) * (het - 0.5 * used)
                radius = 0.5 * np.abs(1 - 2 * oriented) * (possible.sum(axis=1) - used)
            else:
                weighted = radius = np.zeros(len(d))
            record = np.column_stack(
                [
                    np.ones(len(d)),
                    possible.sum(axis=1),
                    used,
                    het,
                    weighted,
                    radius,
                    bad,
                    trio,
                    np.full(len(d), oriented is not None),
                ]
            )
            for c in np.unique(chrom):
                for k, label in enumerate(self.strata):
                    sel = (chrom == c) & (quality == k)
                    if sel.any():
                        self.totals[c, group, label, who] += record[sel].sum(axis=0)

    def save(self, stage):
        """Two orientations use the same trios. Do not sum called_trios over them."""
        filename = "transmission_qc.tsv"
        with (stage / filename).open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(self.columns)
            for key in sorted(self.totals):
                m, eligible, n, h, w, radius, bad, trios, oriented = self.totals[key]
                if oriented not in (0.0, m):
                    raise ValueError("Inconsistent use of oriented frequencies for transmission QC")
                writer.writerow(
                    (
                        *key,
                        int(m),
                        int(eligible),
                        int(n),
                        1.0 - n / eligible if eligible else "",
                        int(h),
                        h / n - 0.5 if n else "",
                        h / eligible - 0.5 if eligible else "",
                        (h + eligible - n) / eligible - 0.5 if eligible else "",
                        w / n if oriented and n else "",
                        (w - radius) / eligible if oriented and eligible else "",
                        (w + radius) / eligible if oriented and eligible else "",
                        int(bad),
                        int(trios),
                    )
                )
        return dict(
            file=filename,
            two_parent_families=len(self.child),
            markers=self.markers,
            seed=67123,
            status="observed" if len(self.child) else "no_complete_trios",
        )
