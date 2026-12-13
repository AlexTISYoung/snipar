"""Fast, phenotype-free choice of the sibling HMM on one chromosome.

The four-distinct-homolog model is a good approximation for most outbred
pairs. Autozygosity is not required for a cross-parent match. Also look for
a long match which the ordinary physical sharing path fails to explain.
"""
import numpy as np
from numba import njit

ORDINARY, ROH, EXTRA, SIBSHIP, SCAFFOLD, UNPHASED, MISSING = range(7)
REASONS = ("ordinary", "homozygosity", "additional_match", "multiple_siblings",
           "marker_support", "unphased", "missing_calls")
MIN_MARKERS = 100
MIN_CM = 2.
GAP_CM = .5


def support(cm):
    """The short scan is calibrated for a common-marker scaffold."""
    span = float(cm[-1] - cm[0]) if len(cm) else 0.
    return (span >= MIN_CM and len(cm) >= MIN_MARKERS and
            MIN_MARKERS / MIN_CM <= len(cm) / span <= 300.)


def counts(reason):
    n = np.bincount(reason, minlength=len(REASONS))
    if len(n) != len(REASONS):
        raise ValueError("Unknown sibling model selection reason")
    return {k: int(v) for k, v in zip(REASONS, n)}


@njit(cache=True, nogil=True)
def _run(cm, path, calls, person, a, b):
    """At most one mismatch. Reset at a gap or an incompatible physical state.

    person >= 0 compares two copies in one person. Otherwise a,b index
    haplotypes in two siblings. A negative a compares the unordered genotypes.
    All calls reaching this routine have been checked for completeness.
    """
    start = 0
    last = -1
    for j in range(len(cm)):
        if j and cm[j] - cm[j - 1] > GAP_CM:
            start = j
            last = -1
        if person >= 0:
            mismatch = calls[person, j, 0] != calls[person, j, 1]
        else:
            if path[j] >= (2 if a < 0 else 1):
                start = j + 1
                last = -1
                continue
            if a < 0:
                mismatch = (calls[0, j, 0] + calls[0, j, 1] !=
                            calls[1, j, 0] + calls[1, j, 1])
            else:
                mismatch = calls[0, j, a] != calls[1, j, b]
        if mismatch:
            if last >= 0:
                start = last + 1
            last = j
        if j - start + 1 >= MIN_MARKERS and cm[j] - cm[start] >= MIN_CM:
            return True
    return False


@njit(cache=True, nogil=True)
def choose(cm, path, calls):
    """Return the first reason to fit the general model, or ORDINARY.

    Calls have shape (2 + parents, markers, 2), with the two children
    first. Both possible haplotype orders in either child are allowed.
    """
    for i in range(calls.shape[0]):
        for j in range(calls.shape[1]):
            if calls[i, j, 0] < 0 or calls[i, j, 1] < 0:
                return MISSING
    for i in range(calls.shape[0]):
        if _run(cm, path, calls, i, 0, 1):
            return ROH
    # A tract identical across both copies can be recognized from the
    # genotypes even when the phased sequences contain switches.
    if _run(cm, path, calls, -1, -1, -1):
        return EXTRA
    for a in range(2):
        for b in range(2):
            if _run(cm, path, calls, -1, a, b):
                return EXTRA
    return ORDINARY
