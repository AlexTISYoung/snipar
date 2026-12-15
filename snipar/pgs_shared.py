"""Family-matched scores and coverage for observed PGS.

The ordinary PGS uses every call available to each person. These extra fields
let a downstream regression form contrasts on the same variants in one nuclear
family, including when the two transmitted copies required orientation.
"""
from dataclasses import dataclass

import numpy as np
from numba import njit


_FIELDS = ('proband', 'paternal', 'maternal', 'paternal_haplotype', 'maternal_haplotype')


@njit(cache=True, inline='always')
def _dose(data, row, col):
    if row < 0:
        return -1.
    if data.shape[2] == 1:
        value = data[row, col, 0]
        return value if np.isfinite(value) and 0 <= value <= 2 else -1.
    a, b = data[row, col, 0], data[row, col, 1]
    return -1. if min(a, b) < 0 else float(a + b)


@njit(cache=True, nogil=True)
def _accumulate(data, columns, child, parents, order, offsets, target, paternal,
                effect, center, mass, sums):
    """Test the whole sibship before accumulating any member's contribution.

    data contains either diploid dosages or the two calls already decoded by
    duoHMM. paternal is empty for a dosage-only block. Otherwise -1 denotes a
    missing or incompatible transmission. No marker-by-family mask is stored.
    """
    phased = paternal.size > 0
    for g in range(len(offsets) - 1):
        start, end = offsets[g], offsets[g + 1]
        father, mother = parents[order[start]]
        for j in range(len(columns)):
            col = columns[j]
            f, m = _dose(data, father, col), _dose(data, mother, col)
            if (father >= 0 and f < 0) or (mother >= 0 and m < 0):
                continue
            usable = True
            for k in range(start, end):
                i = order[k]
                if _dose(data, child[i], col) < 0 or (phased and paternal[i, j] < 0):
                    usable = False
                    break
            if not usable:
                continue
            for k in range(start, end):
                i = order[k]
                r = target[i]
                if r >= len(sums):  # unselected sibling used for the common mask
                    continue
                x = _dose(data, child[i], col)
                # All axes use the same genotype and origin checks. A zero
                # denotes a marker not requested (or unmatched) on this axis.
                for axis in range(effect.shape[1]):
                    w, c = effect[j, axis], center[j, axis]
                    if w == 0 or not np.isfinite(c):
                        continue
                    sums[r, 0, axis] += w * (x - c)
                    if father >= 0:
                        sums[r, 1, axis] += w * (f - c)
                    if mother >= 0:
                        sums[r, 2, axis] += w * (m - c)
                    if phased:
                        a = paternal[i, j]
                        sums[r, 3, axis] += w * (a - c / 2)
                        sums[r, 4, axis] += w * (x - a - c / 2)
                    sums[r, 5, axis] += 1
                    sums[r, 6, axis] += mass[j, axis]


def family_rows(children, parents, groups, sib_rows, sib_groups):
    """Keep --keep's unreported siblings in the mask and separate all singletons."""
    groups = groups.copy()
    if len(sib_rows) > np.count_nonzero(groups >= 0):
        extra = ~np.isin(sib_rows, children)
        representatives = np.empty(sib_groups.max() + 1, dtype=np.intp)
        in_sibs = np.flatnonzero(groups >= 0)
        representatives[groups[in_sibs]] = in_sibs
        children = np.concatenate((children, sib_rows[extra]))
        parents = np.vstack((parents, parents[representatives[sib_groups[extra]]]))
        groups = np.concatenate((groups, sib_groups[extra]))
    singletons = np.flatnonzero(groups < 0)
    groups[singletons] = -1 - np.arange(len(singletons))
    return children, parents, groups


class SharedBlock:
    """Partition the children once and reuse the partition across marker blocks."""

    def __init__(self, groups, target, sums, centers, mass):
        self.target, self.sums = target, sums
        self.centers, self.mass = centers, mass
        self.order = np.argsort(groups[target], kind='stable')
        ordered = groups[target[self.order]]
        self.offsets = np.r_[0, np.flatnonzero(np.diff(ordered)) + 1, len(ordered)]

    def add(self, data, columns, children, parents, paternal, effect, means, index):
        # Each weight file may supply its own independent reference.
        center = self.centers[index]
        center = np.where(np.isnan(center), means[:, None], center)
        if data.ndim == 2:
            data = data[:, :, None]
        _accumulate(data, columns, children, parents, self.order, self.offsets, self.target,
                    paternal, effect, center, self.mass[index], self.sums)


@dataclass
class SharedScores:
    sums: np.ndarray
    total: int
    metric: str
    oriented: bool

    def combine(self, other, left, right, changed):
        if self.total != other.total or self.metric != other.metric:
            raise ValueError("Robust PGS chromosomes must use the same weight panel")
        values = self.sums[left] + other.sums[right]
        # A parent present on only some chromosomes cannot supply a comparable
        # full-panel contrast. Preserve the ordinary scores, flag this row for QC.
        # NaN remains invalid after adding any subsequent chromosome.
        values[changed] = np.nan
        return SharedScores(values, self.total, self.metric, self.oriented and other.oriented)

    def fields(self, status, phased):
        count = np.nan_to_num(self.sums[:, 5]).astype(np.int64)
        mass = np.nan_to_num(self.sums[:, 6]).clip(0., 1.)
        mass[count == self.total] = 1.
        fields = dict(shared_n=count, shared_total=np.full(len(count), self.total),
                      shared_mass=mass, shared_metric=np.full(len(count), self.metric))
        values = self.sums[:, :5].copy()
        values[count == 0] = np.nan
        values[:, 1:3][status != 0] = np.nan
        values[(status != 0).all(axis=1) | (not self.oriented), 3:5] = np.nan
        for j, name in enumerate(_FIELDS if phased else _FIELDS[:3]):
            fields['shared_' + name] = values[:, j]
        return fields


def matched_weights(weights, index, sign, seen):
    """Use every requested nonzero weight in both coverage denominators."""
    if seen is not None:
        if seen[index].any():
            raise ValueError('Weighted SNP IDs must be unique across chromosomes')
        seen[index] = True
    mass = np.square(weights.weights.astype(float, copy=False))
    freq = getattr(weights, 'a1_freq', None)
    center = None
    if freq is not None:
        if not np.all(np.isfinite(freq) & (freq > 0) & (freq < 1)):
            raise ValueError('A1_FREQ must be strictly between 0 and 1 for all nonzero weights')
        mass *= 2 * freq * (1 - freq)
        # Reference frequencies are supplied for the weight file's A1.
        center = 2 * np.where(sign > 0, freq[index], 1 - freq[index])
    total = mass.sum()
    if not np.isfinite(total) or total <= 0:
        raise ValueError('PGS weights need positive finite total squared mass')
    return center, mass[index] / total
