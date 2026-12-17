"""Parental dosage using the full phased-pair posterior from SNIPar."""

from typing import NamedTuple

import numpy as np
from numba import njit


class EightStateDosage(NamedTuple):
    """Expected number of allele-1 copies in the parents and updated IBD masses."""

    direct: np.ndarray
    same_counts: np.ndarray
    restored: np.ndarray
    restored_prob: np.ndarray


@njit(cache=True)
def _call_likelihood(allele, error):
    if allele < 0:
        return 1.0, 1.0
    if allele == 1:
        return error, 1.0 - error
    return 1.0 - error, error


@njit(cache=True)
def _integrate(h, freq, post, weight, error):
    out = np.zeros((3, len(freq)))
    prob = np.zeros((len(freq), 3))
    for t in range(len(freq)):
        p = freq[t]
        count_prob = np.zeros(3)
        conditional = np.zeros(3)
        for state in range(8):
            mass = post[t, state]
            if mass == 0:
                continue
            # The SNIPar pair code is 4 * crossed + 2 * shared_0 + shared_1.
            total, ratio, count = 0.0, 1.0, 0
            for k in range(2):
                a0, a1 = _call_likelihood(h[0, t, k], error[0, t])
                b0, b1 = _call_likelihood(h[1, t, k ^ (state >> 2)], error[1, t])
                first = (1.0 - p) * a0 + p * a1
                second = (1.0 - p) * b0 + p * b1
                if (state >> (1 - k)) & 1:
                    shared = (1.0 - p) * a0 * b0 + p * a1 * b1
                    total += p * a1 * b1 / shared + p
                    ratio *= shared / (first * second)
                    count += 1
                else:
                    total += p * a1 / first + p * b1 / second
            # Common independent marker factors cancel across alignments.
            full = mass * ratio ** (1.0 - weight[t])
            out[0, t] += mass * total
            count_prob[count] += mass
            prob[t, count] += full
            conditional[count] += full * total
        out[0, t] /= count_prob.sum()
        for k in range(3):
            if prob[t, k] > 0:
                out[1, t] += count_prob[k] * conditional[k] / prob[t, k]
        out[1, t] /= count_prob.sum()
        out[2, t] = conditional.sum() / prob[t].sum()
        prob[t] /= prob[t].sum()
    return out, prob


def eight_state_sum(haplotypes, freqs, state_posterior, *, weights=None, allele_error=0.0005):
    """Impute both absent parents from two full siblings, without re-running IBD.

    Supply the arrays used with ``snipar.ibd_phased.infer_phased_pair``
    and its returned ``.state_posterior`` (markers by eight). The input
    layout here follows SNIPar, (2, markers, 2), calls 0 or 1, missing
    calls -1 or NaN. For a copying Chromosome use only the typed rows
    of ``chrom.sibs`` and transpose the first two axes before both calls.
    Use allele-1 frequencies and the same allele errors and marker
    weights as in the decoder. Errors broadcast to (2, markers).

    The three marker-length outputs count 0 to 4 parental alleles.
    ``direct`` averages over the supplied states. ``same_counts`` restores
    the focal LD-weighted emission within each IBD count while retaining
    the original IBD0/1/2 masses. ``restored`` also updates count masses,
    returned as ``restored_prob`` (markers by three). All flanking marker
    weights remain unchanged. Omitting weights leaves the posterior alone.
    """
    h = np.asarray(haplotypes)
    f = np.asarray(freqs, dtype=float)
    if f.ndim != 1 or not f.size or not np.all((f >= 0) & (f <= 1)):
        raise ValueError("Expected one frequency in [0, 1] per marker.")
    if h.shape != (2, f.size, 2) or h.dtype.kind not in "biuf":
        raise ValueError("Expected two phased siblings with shape (2, markers, 2).")
    if h.dtype.kind == "f":
        h = np.where(np.isnan(h), -1, h)
    if not np.isin(h, [-1, 0, 1]).all():
        raise ValueError("Alleles must be 0, 1, -1 or NaN.")
    post = np.asarray(state_posterior, dtype=float)
    if (
        post.shape != (f.size, 8)
        or not np.all(post >= 0)
        or not np.allclose(post.sum(axis=1), 1.0, rtol=3e-6, atol=1e-8)
    ):
        raise ValueError("Expected eight normalized posterior probabilities per marker.")
    w = np.ones_like(f) if weights is None else np.asarray(weights, dtype=float)
    if w.shape != f.shape or not np.all((w >= 0) & (w <= 1)):
        raise ValueError("Expected marker weights in [0, 1].")
    e = np.broadcast_to(np.asarray(allele_error, dtype=float), (2, f.size))
    if not np.all((e >= 1.0e-15) & (e <= 0.5)):
        raise ValueError("Allele error probabilities must be in [1e-15, 0.5].")
    out, prob = _integrate(np.ascontiguousarray(h, dtype=np.int8), f, post, w, e)
    return EightStateDosage(*out.clip(0.0, 4.0), prob)
