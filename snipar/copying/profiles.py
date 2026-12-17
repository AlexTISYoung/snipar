"""Cross-chromosome learning of two anonymous parental copying profiles.

Each training chromosome is summarized independently. A source-pair model
integrates switch errors on each child's two slots. The log likelihoods
are averaged across siblings so repeated transmissions do not supply
independent population evidence. Optional donor-specific effects use the
repeatability of donor starts across two disjoint sets of chromosomes.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from typing import NamedTuple, Optional

import numpy as np
from numba import njit

from ._donors import paint, refresh, switch_prior
from .model import Chromosome, _conditional, _frequency, _orient, predict


@dataclass
class Profiles:
    """A fitted distribution over donors, indexed by anonymous parental side."""
    training: tuple
    sources: np.ndarray
    mixture: np.ndarray
    weights: np.ndarray
    order_log_odds: float
    recurrence: np.ndarray
    rate: float
    mutation: float
    error: float
    switch: Optional[float]

    def predict(self, key, chromosome, *, shared=False, anchor=0., **kwargs):
        """Name side A using independent log odds plus training-chromosome maps."""
        if key in self.training:
            raise ValueError("The prediction chromosome was used for training.")
        # Pooling destroys the association between the original donor
        # profiles and their sex labels, so do not carry over those odds.
        order = 0.0 if shared else self.order_log_odds + anchor
        kwargs.setdefault('rate', self.rate)
        kwargs.setdefault('mutation', self.mutation)
        kwargs.setdefault('error', self.error)
        kwargs.setdefault('switch', self.switch)
        return predict(chromosome, self.weights, shared=shared,
                       order_log_odds=order, **kwargs)


class _Summary(NamedTuple):
    scores: np.ndarray
    mixture: np.ndarray
    log_ratio: float
    starts: np.ndarray


def _check(chromosomes, labels):
    if not isinstance(chromosomes, Mapping) or not chromosomes:
        raise ValueError("Provide a nonempty mapping from chromosome IDs to Chromosome objects.")
    if not all(isinstance(z, Chromosome) for z in chromosomes.values()):
        raise TypeError("Expected Chromosome objects.")
    first = next(iter(chromosomes.values()))
    people = first.ref.shape[1] // 2
    for z in chromosomes.values():
        if z.ref.shape[1] != 2*people or z.sibs.shape[1] != first.sibs.shape[1]:
            raise ValueError("Use consistent reference and sibling rosters across chromosomes.")
    labels = np.zeros(people, dtype=int) if labels is None else np.asarray(labels)
    if labels.shape != (people,):
        raise ValueError("Supply one source label per diploid reference person.")
    if labels.dtype.kind in "fc" and not np.isfinite(labels).all():
        raise ValueError("Nonfinite donor source.")
    return np.unique(labels, return_inverse=True)


@njit(cache=True)
def _order_score(logs, sw):
    """Integrate both slot permutations of a pair of fixed sources."""
    m, n, _, g = logs.shape
    scores = np.zeros((g, g))
    for j in range(g):
        for k in range(j, g):
            for i in range(n):
                p = 0.5
                for t in range(m):
                    p = p * (1-sw[t, i]) + (1-p)*sw[t, i]
                    a = p*np.exp(logs[t, i, 0, j] + logs[t, i, 1, k])
                    b = (1-p)*np.exp(logs[t, i, 0, k] + logs[t, i, 1, j])
                    scores[j, k] += np.log(a+b) / n
                    p = a / (a+b)
            scores[k, j] = scores[j, k]
    return scores


def _mixture(scores, temperature):
    """Fold both orders, retaining a small floor on every donor source."""
    if not np.isfinite(temperature) or temperature <= 0:
        raise ValueError("Expected a positive temperature.")
    prob = np.exp((scores - scores.max()) * temperature)
    prob /= prob.sum()
    folded = np.triu(prob) + np.tril(prob, -1).T
    q = np.stack((folded.sum(axis=1), folded.sum(axis=0)))
    return 0.997*q + 0.003/len(prob)


def _summary(z, groups, rate, mutation, error, switch, temperature, recurrence, seed):
    z.validate()
    m, n = z.sibs.shape[:2]
    g = groups.max() + 1
    k = z.ref.shape[1]
    rho = refresh(z.cm, rate)
    if g == 1 and not recurrence and switch is None:
        return _Summary(np.zeros((1, 1)), np.ones((2, 1)), 0., np.zeros((2, k//2)))
    sw = switch_prior(z, rho, mutation, error, switch)
    logs = np.zeros((m, n, 2, g))
    if g > 1:
        for group in range(g):
            ref = np.ascontiguousarray(z.ref[:, np.repeat(groups == group, 2)])
            w = np.full(ref.shape[1], 1.0/ref.shape[1])
            for j in range(n):
                for a in (0, 1):
                    h = z.sibs[:, j, a]
                    result = paint(ref, rho, h == 0, h == 1, w, mutation, error)
                    logs[:, j, a, group] = result.score
    scores = _order_score(logs, sw)
    mixture = _mixture(scores, temperature)
    person = mixture[:, groups] / np.bincount(groups)[groups]
    weights = np.repeat(0.5 * person, 2, axis=1)
    freq = _frequency(z.ref, weights, mutation)
    rng = np.random.default_rng(seed)
    uniforms = rng.random((int(recurrence), m))
    fits, p, _, _, _ = _orient(z, rho, weights, freq, sw, mutation, error,
                                None, uniforms, 0.0, 0.15)
    counts = np.zeros_like(weights)
    if recurrence:
        # Use a uniform donor distribution for the recurrence statistic.
        # Otherwise prior source preferences could reinforce themselves.
        uniform = np.full_like(weights, 1.0/k)
        for fit, sex, prob in zip(fits, (z.sex, z.sex[::-1]), (p, 1-p)):
            _, _, _, starts = _conditional(z, rho, uniform, fit.sample[0], sex,
                                            rng, mutation, error)
            counts += prob * starts
    return _Summary(scores, mixture, fits[0].ll - fits[1].ll,
                    counts.reshape(2, -1, 2).sum(2))


def _pool(records, sources, groups, temperature, rate, mutation, error, switch):
    q = _mixture(sum(v.scores for v in records.values()), temperature)
    halves = np.zeros((2, 2, len(groups)))
    order = 0.
    for j, v in enumerate(records.values()):
        agreement = np.clip(0.5 * (v.mixture[0] - v.mixture[1]) @ (q[0] - q[1]), -1., 1.)
        order += agreement * np.clip(v.log_ratio, -3., 3.)
        halves[j % 2] += 0.5 * ((1+agreement)*v.starts + (1-agreement)*v.starts[::-1])
    person = np.zeros((2, len(groups)))
    recurrence = np.zeros(len(sources))
    for group in range(len(sources)):
        ix = groups == group
        a, b = halves[:, :, ix]
        n = ix.sum()
        # Estimate within-source shrinkage using opposite chromosome sets.
        u, v = a.sum(1, keepdims=True), b.sum(1, keepdims=True)
        ok = ((u+v) > 30.) & (u > 3.) & (v > 3.)
        x = np.where(ok, n*a/np.maximum(u, 1e-12)-1., 0.)
        y = np.where(ok, n*b/np.maximum(v, 1e-12)-1., 0.)
        strength = np.clip(4*(x*y).sum()/max(1e-12, np.square(x+y).sum()), 0., 0.9)
        recurrence[group] = strength
        effect = np.where(ok, np.clip((a+b)*n/np.maximum(u+v, 1e-12), 0.025, 12.), 1.)
        effect /= effect.mean(1, keepdims=True)
        person[:, ix] = q[:, group, None] * (1 + strength*(effect-1)) / n
    return Profiles(tuple(records), sources, q, np.repeat(0.5*person, 2, axis=1),
                    float(order), recurrence, rate, mutation, error,
                    float(switch) if np.isscalar(switch) else None)


def _summarize(chromosomes, labels, rate, mutation, error, switch, temperature,
               recurrence, seed):
    if not (0 < mutation < 0.5 and 0 < error < 0.5):
        raise ValueError("Mutation and error probabilities must be in (0, 0.5).")
    sources, groups = _check(chromosomes, labels)
    records = {}
    for j, (key, z) in enumerate(chromosomes.items()):
        sw = switch[key] if isinstance(switch, Mapping) else switch
        records[key] = _summary(z, groups, rate, mutation, error, sw, temperature,
                                bool(recurrence), np.random.SeedSequence(seed, spawn_key=(j,)))
    return records, sources, groups


def learn_profiles(chromosomes, labels=None, *, temperature=0.55, recurrence=True,
                   seed=6252, rate=90., mutation=0.0005, error=0.0005, switch=None):
    """Estimate copying weights using training chromosomes only.

    Supply the same ordered reference people (adjacent haplotypes) and
    siblings across chromosomes. labels gives a source per person. With
    labels=None, all people belong to one source. The donor distribution
    can still adapt to recurrent sharing, but the two sides are then
    exchangeable. Use recurrence=False for ancestry-only weights. No
    parental labels, genotypes or target-chromosome scores are needed.
    The fitted model stores rate, mutation, error and a scalar switch
    probability. Supply a new switch matrix when using interval hazards.
    """
    records, sources, groups = _summarize(chromosomes, labels, rate, mutation,
                                         error, switch, temperature, recurrence, seed)
    return _pool(records, sources, groups, temperature, rate, mutation, error, switch)


def cross_fit(chromosomes, labels=None, *, temperature=0.55, recurrence=True,
              seed=6252, rate=90., mutation=0.0005, error=0.0005, switch=None,
              shared=False, passes=1, paths=4, replace_prior=True, penalty=0.15,
              anchor=0., return_profiles=False):
    """Predict each chromosome from profiles trained on every other chromosome.

    Return a mapping from chromosome key to Prediction. With return_profiles,
    also return a mapping to the corresponding Profiles. switch can be a
    scalar, None or a mapping of marker-by-child transition matrices. anchor
    can be a scalar or a mapping of independent sex-assignment log odds.
    """
    if not isinstance(chromosomes, Mapping) or len(chromosomes) < 2:
        raise ValueError("Cross-fitting needs at least two distinct chromosomes.")
    records, sources, groups = _summarize(chromosomes, labels, rate, mutation,
                                         error, switch, temperature, recurrence, seed)
    fits, profiles = {}, {}
    for j, (key, z) in enumerate(chromosomes.items()):
        train = {k: v for k, v in records.items() if k != key}
        model = _pool(train, sources, groups, temperature, rate, mutation, error, switch)
        fits[key] = model.predict(
            key, z, shared=shared, passes=passes, paths=paths, rate=rate,
            mutation=mutation, error=error, replace_prior=replace_prior,
            switch=switch[key] if isinstance(switch, Mapping) else switch,
            anchor=anchor[key] if isinstance(anchor, Mapping) else anchor,
            seed=np.random.SeedSequence(seed, spawn_key=(j, 1)), penalty=penalty)
        if return_profiles:
            profiles[key] = model
    return (fits, profiles) if return_profiles else fits
