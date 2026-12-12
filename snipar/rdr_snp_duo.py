"""Heterozygosity contrast when only one parent has a genotype.

This is a signed instrument for an additive effect, not an inferred allele.
Use all offspring of each eligible heterozygous parent regardless of the
offspring genotype. Selecting solely homozygous children breaks centering.
"""
import numpy as np


def oriented_frequency(row, maf=None):
    """Read frequency of the named allele. A folded MAF is insufficient."""
    a1, a2 = str(row["a1"]).upper(), str(row["a2"]).upper()
    bases = {"A", "C", "G", "T"}
    if a1 == a2 or a1 not in bases or a2 not in bases:
        raise ValueError("Expected distinct A/C/G/T alleles in the frequency reference")
    freq = float(row["a1_freq"])
    if not 0 <= freq <= 1:
        raise ValueError("Invalid frequency for the named allele")
    if maf is not None and abs(min(freq, 1.0 - freq) - maf) > 1.0e-6:
        raise ValueError("Reference maf and a1_freq disagree")
    return a1, a2, freq


def align_frequency(ref, alt, a1, a2, freq):
    """No strand guessing. Frequencies must use the analysis genome strand."""
    if (ref, alt) == (a2, a1):
        return freq
    if (ref, alt) == (a1, a2):
        return 1.0 - freq
    raise ValueError("Frequency reference alleles disagree with the genotype input")


def heterozygosity_adjustment(children, parents, starts, sizes, frequency):
    """Return the shared correction for each one-parent sibship and marker.

    All arrays are marker-major. Children of each parent occupy a consecutive
    block beginning at starts. The result is zero on missing parent or child
    calls. The caller separately applies the whole-family SNP missingness rule.

    For heterozygous P, H=1[g=1]-1/2=(1-2u)(t-1/2), where g=t+u.
    Conditional on the other allele u, E[H]=0 by fair segregation of t.
    The independent reference weight 1-2p gives allele orientation and down-
    weights variants near frequency 1/2. It is not the genetic derivative.
    """
    children = np.asarray(children)
    parents = np.asarray(parents)
    frequency = np.asarray(frequency, dtype=np.float64)
    if (
        children.ndim != 2
        or parents.shape != (len(children), len(starts))
        or frequency.shape != (len(children),)
        or not len(starts)
        or not np.all((frequency >= 0.0) & (frequency <= 1.0))
    ):
        raise ValueError("Invalid one-parent dosage matrix or coded allele frequency")
    if (
        np.shape(sizes) != (len(starts),)
        or np.any(np.asarray(sizes) < 1)
        or starts[0] != 0
        or not np.array_equal(np.diff(np.r_[starts, children.shape[1]]), sizes)
    ):
        raise ValueError("Expected complete, consecutive one-parent sibships")
    valid = np.logical_and.reduceat(children >= 0, starts, axis=1) & (parents == 1)
    total = np.add.reduceat(children == 1, starts, axis=1, dtype=np.int64)
    mean = total / sizes
    correction = (1.0 - 2.0 * frequency[:, None]) * (mean - 0.5)
    correction[~valid] = 0.0
    return correction.astype(np.float32), int(valid.sum())
