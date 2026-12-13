"""Use family HBD posterior dosages only with the same observed relatives and marker evidence."""
import logging

import numpy as np

from snipar.ibd_hbd_io import call_codes
from snipar.ibd_semantics import PARENTAL, require_quantity
from snipar.utilities import encode_str_array


class FamilyHBDImputation:
    """Align family posteriors by child set, typed parents, SNP ID, bp, alleles and genotype calls.

    Markers absent from IBD inference retain the existing SNIPar imputation.
    A dosage at one SNP must never be interpolated to another SNP.
    """

    def __init__(self, source, sibships, genotypes, positions, markers, alleles):
        group = self.group = source.file["hbd"]
        n = len(source.positions)
        if group.attrs.get("version") != 1:
            raise ValueError("Unknown family HBD posterior version")
        self.phased = bool(group.attrs["phased"])
        if self.phased and not genotypes.with_phases:
            raise ValueError("Phased HBD posterior requires the original phased genotypes")
        self.reference = None
        if "reference_frequency" in group and genotypes.matched_pcs is None:
            self.reference = group["reference_frequency"][:]
            if self.reference.shape != (n,) or not np.all((self.reference >= 0) & (self.reference <= 1)):
                raise ValueError("Invalid HBD reference frequency")
        rows = len(group["families"])
        if (
            group["families"].shape != (rows, 6)
            or group["calls"].shape != (rows, n)
            or group["parental"].shape != (rows, n, 3)
            or group["alleles"].shape != (n, 2)
            or source.variant_ids is None
        ):
            raise ValueError("Malformed family HBD posterior")
        require_quantity(group["parental"], PARENTAL)
        # Do not expose a masked parent through a posterior conditioned on
        # that parent's genotype. A different set of children also changes
        # the conditioning information.
        wanted = {}
        for i, row in enumerate(sibships.itertuples(index=False)):
            if not 2 <= len(row.IID) <= 4:
                continue
            key = (
                tuple(sorted(row.IID)),
                row.FATHER_ID if row.has_father else b"",
                row.MOTHER_ID if row.has_mother else b"",
            )
            wanted.setdefault(key, []).append(i)
        self.rows = []
        for j, names in enumerate(group["families"][:]):
            children = tuple(x for x in names[:4] if x)
            key = (tuple(sorted(children)), *names[4:])
            if key in wanted:
                targets = wanted.pop(key)
                people = [genotypes.id_rows[x] for x in names if x]
                self.rows.append((j, targets, np.asarray(people, dtype=np.intp), len(children)))
        self.source = np.full(len(markers), -1, dtype=np.intp)
        self.flip = np.zeros(len(markers), dtype=bool)
        # Repeated IDs at the same physical coordinate are ambiguous. Only
        # apply a joint dosage when the match is unique on both axes.
        ids = encode_str_array(markers)
        keys = np.rec.fromarrays((positions, ids), names="bp,id")
        stored = np.rec.fromarrays((source.positions, source.variant_ids), names="bp,id")
        _, a, b = np.intersect1d(keys, stored, return_indices=True)
        if len(b):

            def unique_at(values, index):
                _, inverse, counts = np.unique(values, return_inverse=True, return_counts=True)
                return counts[inverse.reshape(-1)[index]] == 1

            good = unique_at(keys, a) & unique_at(stored, b)
            a, b = a[good], b[good]
            given = encode_str_array(alleles)[a]
            expected = group["alleles"][:][b]
            same = np.all(given == expected, axis=1)
            reverse = np.all(given == expected[:, ::-1], axis=1)
            if not (same ^ reverse).all():
                raise ValueError("HBD allele mismatch for a matching marker ID and position")
            self.source[a] = b
            self.flip[a] = reverse
        logging.info("Matched %d families and %d markers to joint HBD posteriors", len(self.rows), len(b))

    def apply(self, first, stop, phased, dosages, frequencies, metadata):
        columns = self.source[first:stop]
        valid = np.flatnonzero(columns >= 0)
        counts = metadata["hbd_num_sibships"] = np.zeros(stop - first, dtype=np.int64)
        if not len(valid) or not self.rows:
            return
        # Bound I/O even for a sparse imputation target on a dense IBD grid.
        order = valid[np.argsort(columns[valid])]
        tiles = columns[order] // 65536
        blocks = np.split(
            order, np.flatnonzero((np.diff(tiles) > 0) | (np.diff(columns[order]) > 128)) + 1
        )
        for js in blocks:
            for start in range(0, len(js), 65536):
                selected = js[start : start + 65536]
                self._tile(
                    columns,
                    selected,
                    self.flip[first:stop][selected],
                    phased if self.phased else dosages,
                    frequencies,
                    metadata,
                    counts,
                )

    def _tile(self, columns, selected, flip, calls, freq, out, counts):
        positions = columns[selected]
        lo, hi = positions[0], positions[-1] + 1
        subset = positions - lo
        for j, targets, people, n in self.rows:
            moments = self.group["parental"][j, lo:hi][subset]
            usable = np.isfinite(moments).all(axis=1)
            if not usable.any():
                continue
            current = calls[people[:, None], selected]
            if flip.any():
                v = current[:, flip]
                current[:, flip] = np.where(v < 0, v, (1 if self.phased else 2) - v)
            if np.any(call_codes(current) != self.group["calls"][j, lo:hi][subset]):
                raise ValueError(
                    "Family HBD calls differ from the original input genotypes or phase order"
                )
            cols = selected[usable]
            base, coefficient, observed = moments[usable].T
            # As in the ordinary imputer, estimate the missing side's
            # frequency using the sibling mean and any typed parent's PCs.
            p = freq[people[:n, None], cols].mean(axis=0)
            if len(people) > n:
                p = np.clip(2 * p - freq[people[-1], cols], 0.0, 1.0)
            rev = flip[usable]
            allele_frequency = (
                np.where(rev, 1.0 - p, p) if self.reference is None else self.reference[positions[usable]]
            )
            dosage = base + coefficient * allele_frequency
            dosage = np.where(rev, 2.0 - dosage, dosage)
            if (
                not np.isfinite(dosage).all()
                or np.any((dosage < -1e-5) | (dosage > 2 + 1e-5))
                or np.any((observed < 2) | (observed > 4))
            ):
                raise ValueError("Invalid HBD dosage or physical copy count")
            for i in targets:
                out["imputed_par_gts"][i, cols] = np.clip(dosage, 0.0, 2.0)
                out["num_expected_observed_parental_alleles"][i, cols] = observed
                counts[cols] += 1
