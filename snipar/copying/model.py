"""Joint imputation for phased full siblings with neither parent observed.

The family likelihood is a composite approximation. Each conditional
Li--Stephens smoother uses the entire donor panel. Inference integrates
the relative transmission states, child switches and parental orders,
then samples absolute transmission paths to estimate dosage corrections.
"""
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from numba import njit
from scipy.special import expit

from . import _family
from ._donors import paint, refresh, switch_prior


@dataclass
class Chromosome:
    """One aligned autosome of an unobserved-parent sibship.

    ref has shape (markers, 2 * reference people) ordered by donor, with
    adjacent haplotypes per person. sibs has shape (markers, children, 2).
    Both contain 0/1 alleles. Set all entries of a sibs row to 2 to mask
    the site in every child. bp is strictly increasing. cm is the population
    map and sex is a (2, markers) map with father first, both in cM.
    """
    ref: np.ndarray
    sibs: np.ndarray
    bp: np.ndarray
    cm: np.ndarray
    sex: np.ndarray

    def __post_init__(self):
        self.ref = np.asarray(self.ref)
        self.sibs = np.asarray(self.sibs)
        self.bp = np.asarray(self.bp, dtype=float)
        self.cm = np.asarray(self.cm, dtype=float)
        self.sex = np.asarray(self.sex, dtype=float)
        self.validate()
        self.ref = np.ascontiguousarray(self.ref, dtype=np.uint8)
        self.sibs = np.ascontiguousarray(self.sibs, dtype=np.uint8)

    def validate(self):
        m = self.bp.size
        if (not m or self.bp.shape != (m,) or self.cm.shape != (m,)
                or self.sex.shape != (2, m)
                or not all(np.isfinite(x).all() for x in (self.bp, self.cm, self.sex))
                or np.any(np.diff(self.bp) <= 0) or np.any(np.diff(self.cm) < 0)
                or np.any(np.diff(self.sex, axis=1) < 0)):
            raise ValueError("Invalid marker order, coordinates or recombination maps.")
        if (self.ref.ndim != 2 or self.ref.shape[0] != m or not self.ref.shape[1]
                or self.ref.shape[1] % 2):
            raise ValueError("Supply adjacent pairs of reference haplotypes per person.")
        # Bound temporary allocations when validating a large reference.
        for start in range(0, m, 256):
            v = self.ref[start:start+256]
            if not ((v == 0) | (v == 1)).all():
                raise ValueError("Reference haplotypes must have 0/1 alleles.")
        h = self.sibs
        if (h.ndim != 3 or h.shape[0] != m or h.shape[1] not in (2, 3, 4)
                or h.shape[2] != 2 or not np.isin(h, (0, 1, 2)).all()
                or not np.all((h == 2) == (h[:, :1, :1] == 2)) or np.all(h == 2)):
            raise ValueError("Use 2–4 siblings with binary or jointly masked (2) rows.")


@dataclass
class Prediction:
    """Marker-first estimates.

    parent, parent_prior, parent_updated and transmitted_parent have two
    columns (father then mother), and child and transmitted_child have one
    column per sibling. parent_prior and parent_updated hold child inference
    fixed and differ only in untransmitted alleles. transmitted_* retain the
    initial carrier-group approximation before conditional path updates.
    ibd indexes marker, sibling pair (lexicographic order), sharing count.
    paternal_slot0 is the probability that the original slot 0 is paternal.
    swap is the minimum-loss phase correction for the original slots, with
    orientation relative to profile A. A global exchange of the two sides
    remains possible. order_probability is P(profile A is paternal).
    """
    parent: np.ndarray
    child: np.ndarray
    parent_prior: np.ndarray
    parent_updated: np.ndarray
    transmitted_parent: np.ndarray
    transmitted_child: np.ndarray
    ibd: np.ndarray
    paternal_slot0: np.ndarray
    switch_probability: np.ndarray
    swap: np.ndarray
    order_probability: float
    log_map_ratio: float

    @property
    def total(self):
        """Dosage of the parental sum, on the 0–4 scale."""
        return self.parent.sum(axis=1)


def _weights(ref, weights, shared):
    k = ref.shape[1]
    if weights is None:
        return np.full((2, k), 1.0 / k)
    w = np.asarray(weights, dtype=float)
    if (w.shape != (2, k) or not np.isfinite(w).all() or np.any(w < 0)
            or not np.allclose(w.sum(1), 1.0, atol=1e-8, rtol=1e-7)):
        raise ValueError("Use two nonnegative, normalized haplotype profiles.")
    w = w / w.sum(1, keepdims=True)
    if shared:
        w[:] = w.mean(axis=0)
    return w


@lru_cache(maxsize=3)
def _subsets(n):
    """Carrier groups and the slot recoding under each possible rephasing."""
    digits = np.arange(3**n)[:, None] // (3**np.arange(n)) % 3
    flip = ((np.arange(2**n)[:, None] >> np.arange(n)) & 1).astype(bool)
    inv = np.where((digits > 0) & flip[:, None], 3 - digits, digits)
    return digits, inv @ (3**np.arange(n))


@njit(cache=True)
def _frequency(ref, w, mutation):
    f = np.empty((len(ref), 2))
    for t in range(len(ref)):
        for j in range(2):
            value = 0.
            for k in range(len(w[j])):
                value += ref[t, k] * w[j, k]
            f[t, j] = mutation + (1 - 2*mutation) * value
    return f


def _tracks(ref, h, rho, w, freq, mutation, error, flip):
    """Two-sided evidence for every possible set of carriers of one copy."""
    m, n = h.shape[:2]
    digits, inv = _subsets(n)
    b = len(digits)
    likelihood = np.ones((m, 2, b))
    dosage = np.empty_like(likelihood)
    dosage[:, :, 0] = freq
    if flip is not None:
        h = np.where(flip[:, :, None], h[:, :, ::-1], h)
    zeros = np.zeros((b, m), dtype=np.uint8)
    ones = np.zeros_like(zeros)
    for code in range(1, b):
        j = np.flatnonzero(digits[code])[-1]
        digit = digits[code, j]
        prev = code - digit * 3**j
        obs = h[:, j, digit - 1]
        zeros[code] = zeros[prev] + (obs == 0)
        ones[code] = ones[prev] + (obs == 1)

    for p in range(2):
        if p == 1 and np.array_equal(w[0], w[1]):
            likelihood[:, 1, :] = likelihood[:, 0, :]
            dosage[:, 1, :] = dosage[:, 0, :]
            break
        for code in range(1, b):
            result = paint(ref, rho, zeros[code], ones[code], w[p], mutation, error)
            likelihood[:, p, code] = np.exp(result.score)
            dosage[:, p, code] = result.dose
    likelihood[h[:, 0, 0] == 2] = 1.0
    if flip is not None:
        # Restore likelihoods to original slots before applying the original
        # phase priors. The same data are never counted as a second observation.
        ix = inv[flip @ (1 << np.arange(n))][:, None, :]
        likelihood = np.take_along_axis(likelihood, ix, axis=2)
        dosage = np.take_along_axis(dosage, ix, axis=2)
    return likelihood.reshape(m, -1), dosage.reshape(m, -1)


def _conditional(chrom, rho, w, sample, sex, rng, mutation, error):
    """Exact donor integration conditional on one sampled inheritance path."""
    h = chrom.sibs
    m, n = h.shape[:2]
    st = _family.layout(n)
    tr = _family.lift(st, sample, sex, rng)
    slot = st.slot[sample]
    obs = np.arange(m)[:, None]
    dose = np.zeros((m, 2, 2))
    starts = np.zeros_like(w)
    missing = np.zeros((m, 2, 2), dtype=bool)
    for p in range(2):
        alleles = h[obs, np.arange(n), slot ^ p]
        for j in (0, 1):
            inherited = tr[:, p] == j
            missing[:, p, j] = ~inherited.any(axis=1)
            result = paint(chrom.ref, rho, (inherited & (alleles == 0)).sum(1),
                           (inherited & (alleles == 1)).sum(1), w[p], mutation, error)
            dose[:, p, j] = result.dose
            starts[p] += result.starts
    child = np.take_along_axis(dose, tr, axis=2).sum(1)
    return dose, child, missing, starts


def _update(chrom, rho, w, freq, dose, fit, sex, rng, mutation, error):
    """Use posterior track dosages as control variates for sampled corrections."""
    n = chrom.sibs.shape[1]
    st = _family.layout(n)
    t = np.arange(len(dose))[:, None]
    delta = np.zeros_like(fit.parent)
    unseen = np.zeros_like(delta)
    child_delta = np.zeros_like(fit.child)
    for sample in fit.sample:
        y, child, missing, _ = _conditional(chrom, rho, w, sample, sex, rng, mutation, error)
        x = dose[t, st.code[sample]].reshape(-1, 2, 2)
        delta += y.sum(2) - x.sum(2)
        unseen += ((y - freq[:, :, None]) * missing).sum(2)
        child_delta += child - np.take_along_axis(x, st.trans[sample], axis=2).sum(1)
    draws = len(fit.sample)
    parent = fit.parent + delta / draws
    return parent, parent - unseen / draws, fit.child + child_delta / draws


def _orient(chrom, rho, weights, freq, sw, mutation, error, flip, uniforms,
            log_odds, penalty):
    e, dose = _tracks(chrom.ref, chrom.sibs, rho, weights, freq, mutation, error, flip)
    fits = [_family.smooth(e, dose, sex, sw, uniforms)
            for sex in (chrom.sex, chrom.sex[::-1])]
    a, b = fits
    p = float(expit(log_odds + a.ll - b.ll))
    change = p * a.change + (1 - p) * b.change
    side = p * a.side + (1 - p) * b.side
    het = chrom.sibs[:, :, 0] != chrom.sibs[:, :, 1]
    swap = _family.decode(side, change, het, penalty)
    return fits, p, change, swap, dose


def predict(chromosome, weights=None, *, shared=False, passes=1, replace_prior=True,
            paths=4, seed=94613, rate=90., mutation=0.0005, error=0.0005,
            switch=None, order_log_odds=0., penalty=0.15, initial_swap=None):
    """Impute all children, their parents, IBD, and phase on one chromosome.

    weights is (2, reference haplotypes), with each row a donor probability
    distribution. shared=True pools the rows before inference. order_log_odds
    supplies independent log odds for the first row being paternal. With
    passes=2, decode the first phase path, recompute copying increments in
    that phase and repeat inheritance inference. paths is the number of
    sampled inheritance paths per sex-map order. Set paths=0 to return the
    carrier approximation without any four-copy correction.

    With paths>0, replace_prior=False leaves the prior on copies no child
    inherited, while still updating carried copies and child genotypes.
    Predictions include both versions from the same paths. Switch rates
    default to a synthetic calibration based on swapping haplotype suffixes.
    Use switch=<scalar> per successive heterozygote or a marker-by-child
    probability matrix for a calibrated alternative. initial_swap is an
    optional binary marker-by-child array of preliminary slot corrections
    from an independent decoder. Output refers to the original slots.
    Inputs contain no parental genotypes or target labels.
    """
    if not isinstance(chromosome, Chromosome):
        raise TypeError("Expected a Chromosome.")
    if passes not in (1, 2) or not isinstance(paths, (int, np.integer)) or paths < 0:
        raise ValueError("Expected one or two passes and a nonnegative path count.")
    if not np.isfinite(order_log_odds) or not 0 <= penalty < np.inf:
        raise ValueError("Check parental order log odds and phase penalty.")
    if not (0 < mutation < 0.5 and 0 < error < 0.5):
        raise ValueError("Mutation and error probabilities must be in (0, 0.5).")
    z = chromosome
    z.validate()
    m, n = z.sibs.shape[:2]
    w = _weights(z.ref, weights, shared)
    rho = refresh(z.cm, rate)
    sw = switch_prior(z, rho, mutation, error, switch)
    freq = _frequency(z.ref, w, mutation)
    rng = np.random.default_rng(seed)
    flip = None
    if initial_swap is not None:
        x = np.asarray(initial_swap)
        if x.shape != (m, n) or not np.isin(x, (0, 1)).all():
            raise ValueError("Supply binary marker-by-child slot corrections.")
        flip = x.astype(np.uint8)
    for step in range(passes):
        count = paths if step == passes - 1 else 0
        uniforms = rng.random((count, m))
        fits, p, change, flip, dose = _orient(
            z, rho, w, freq, sw, mutation, error, flip, uniforms, order_log_odds, penalty)
    a, b = fits
    transmitted = p * a.parent + (1-p) * b.parent[:, ::-1]
    initial_child = p * a.child + (1-p) * b.child
    if paths:
        updated, prior, child = _update(z, rho, w, freq, dose, a, z.sex,
                                       rng, mutation, error)
        other, prior_b, child_b = _update(z, rho, w, freq, dose, b, z.sex[::-1],
                                         rng, mutation, error)
        # A sampled control variate can overshoot a diploid bound. Clip
        # only after combining the two conditional means by map order.
        updated = np.clip(p * updated + (1-p) * other[:, ::-1], 0., 2.)
        prior = np.clip(p * prior + (1-p) * prior_b[:, ::-1], 0., 2.)
        child = np.clip(p * child + (1-p) * child_b, 0., 2.)
    else:
        updated, prior, child = transmitted, transmitted, initial_child
    return Prediction(updated if replace_prior else prior, child, prior, updated,
                      transmitted, initial_child, p * a.ibd + (1 - p) * b.ibd,
                      p * a.side + (1 - p) * (1 - b.side), change, flip, p,
                      a.ll - b.ll)
