"""Check the phased family decoder against an explicit finite-state pedigree model."""
from itertools import combinations, product

import numpy as np
import pytest

from snipar.ibd_phased_joint import infer_phased_joint_family


def dense_reference(calls, pairs, freqs, genetic_map, switch, errors, weights, labels):
    n, m, _ = calls.shape
    states = np.array(list(product(range(2), repeat=3 * n - 2)))
    orientation = states[:, :n]
    # Label the chromosome inherited by the first child as copy zero of each parent.
    zero = np.zeros((len(states), 1), dtype=int)
    father = np.column_stack((zero, states[:, n:2*n-1]))
    mother = np.column_stack((zero, states[:, 2*n-1:]))
    codes = ((father[:, pairs[:, 0]] == father[:, pairs[:, 1]]).astype(int)
             + (mother[:, pairs[:, 0]] == mother[:, pairs[:, 1]]))
    founder = np.array(list(product(range(2), repeat=4)))
    slot0 = np.where(orientation == 0, father, 2 + mother)
    slot1 = np.where(orientation == 1, father, 2 + mother)
    implied = founder[:, np.stack((slot0, slot1), axis=-1)]
    emission = []
    for t, (f, error, w) in enumerate(zip(freqs, errors, weights)):
        prior = np.prod(np.where(founder, f, 1-f), axis=1)
        observed = calls[:, t]
        evidence = np.where(observed < 0, 1, np.where(implied == observed, 1-error, error))
        likelihood = (prior @ evidence.prod(axis=(2, 3))) ** w
        if labels:
            role = labels['parent_origin'][:, t]
            likelihood *= np.where(role < 0, 1, np.where(role == orientation, .99, .01)).prod(axis=1)
            for name, homolog in [('parent_haplotype', father), ('other_parent_haplotype', mother)]:
                copy = labels[name][:, t]
                # Sum over the two possible assignments of physical founder homolog names.
                evidence = [np.where(copy < 0, 1, np.where(copy == (homolog ^ a), .99, .01)).prod(axis=1)
                            for a in (0, 1)]
                likelihood *= (evidence[0] + evidence[1]) / 2
        emission.append(likelihood)
    emission = np.array(emission)

    transitions = []
    for t, gaps in enumerate(np.diff(np.broadcast_to(genetic_map, (2, m))).T):
        orient_diff = orientation[:, None, :] != orientation
        kernel = np.where(orient_diff, switch[:, t], 1-switch[:, t]).prod(axis=2)
        for coordinate, gap in zip((father, mother), gaps):
            r = -np.expm1(-gap/50) / 2
            diff = coordinate[:, None, :] != coordinate
            keep = np.where(diff, r, 1-r).prod(axis=2)
            reverse = np.where(diff, 1-r, r).prod(axis=2)
            kernel *= keep + reverse
        np.testing.assert_allclose(kernel.sum(axis=1), 1.0)
        transitions.append(kernel)

    forward = emission.copy()
    for t in range(1, m):
        forward[t] *= forward[t-1] @ transitions[t-1]
    backward = np.ones_like(forward)
    for t in range(m-2, -1, -1):
        backward[t] = transitions[t] @ (emission[t+1] * backward[t+1])
    family = forward * backward
    family /= family.sum(axis=1, keepdims=True)
    posterior = np.stack([family @ (codes == k) for k in range(3)], axis=-1).transpose(1, 0, 2)
    return posterior, emission, transitions, codes


def best_joint_path_weight(emission, transitions, allowed):
    best = emission[0] * allowed[0]
    for i, trans in enumerate(transitions, start=1):
        best = (best[:, None] * trans).max(axis=0) * emission[i] * allowed[i]
    return best.max()


@pytest.mark.parametrize('guided', (False, True))
@pytest.mark.parametrize("split", [False, True])
def test_dense_family_marginals_and_joint_path(guided, split):
    rng = np.random.default_rng(231)
    n, m = 3, 7
    calls = rng.integers(2, size=(n, m, 2), dtype=np.int8)
    calls[1, 1, 0] = -1
    calls[:, 4] = -1
    genetic_map = np.array([0, 3, 3, 10, 13, 20, 34.])
    if split:
        genetic_map = np.vstack((genetic_map, [0, 12, 14, 14, 32, 34, 34]))
    pairs = np.array([(2, 0), (0, 1), (2, 1)])
    freqs = np.linspace(.1, .7, m)
    switch = rng.uniform(.02, .24, (n, m-1))
    errors = np.linspace(.005, .03, m)
    weights = np.array([1, .35, .8, 0, 1, .65, 1])
    labels = ({key: rng.integers(-1, 2, size=(n, m), dtype=np.int8)
               for key in ('parent_origin', 'parent_haplotype', 'other_parent_haplotype')} if guided else {})
    args = (calls, pairs, freqs, genetic_map, switch, errors)
    hard, marginal = infer_phased_joint_family(*args, weights=weights, posterior=True, **labels)
    expected, emission, transitions, codes = dense_reference(*args, weights, labels)
    np.testing.assert_allclose(marginal, expected, atol=2e-6)
    compatible = np.all(codes[None, :, :] == hard.T[:, None, :], axis=-1)
    # Allow symmetry-related ties. The projected path must attain the unrestricted optimum.
    actual = best_joint_path_weight(emission, transitions, compatible)
    assert actual > 0
    assert actual == pytest.approx(best_joint_path_weight(emission, transitions, np.ones_like(compatible)),
                                   rel=1e-7, abs=0)
    hard_only, none = infer_phased_joint_family(*args, weights=weights, posterior=False, **labels)
    np.testing.assert_array_equal(hard_only, hard)
    assert none is None


def test_four_siblings_marginalize_an_unobserved_child():
    rng = np.random.default_rng(250)
    m = 15
    calls = rng.integers(2, size=(4, m, 2), dtype=np.int8)
    calls[0] = -1
    origins = rng.integers(-1, 2, size=(4, m), dtype=np.int8)
    copies = rng.integers(-1, 2, size=(4, m), dtype=np.int8)
    origins[0] = copies[0] = -1
    pairs = np.array(list(combinations(range(3), 2)))
    freq = np.linspace(.12, .60, m)
    map_cm = np.arange(m) * 1.5
    error = np.full(m, .02)
    switches = rng.uniform(0, .1, (4, m-1))
    def posterior(rows, requested):
        return infer_phased_joint_family(calls[rows], requested, freq, map_cm,
                                         switches[rows], error, posterior=True,
                                         parent_origin=origins[rows], parent_haplotype=copies[rows])[1]
    np.testing.assert_allclose(posterior(slice(None), pairs + 1), posterior(slice(1, None), pairs), atol=2e-6)


def test_multiblock_reconstruction_matches_single_pass(monkeypatch):
    from snipar import ibd_phased_joint

    rng = np.random.default_rng(182)
    markers = 37
    calls = rng.integers(2, size=(4, markers, 2), dtype=np.int8)
    pairs = np.array(list(combinations(range(4), 2)))
    args = calls, pairs, np.linspace(.2, .6, markers), np.arange(markers) * .5, .005, .001
    origin = rng.integers(-1, 2, size=(4, markers), dtype=np.int8)
    expected = infer_phased_joint_family(*args, parent_origin=origin, posterior=True)
    monkeypatch.setattr(ibd_phased_joint, '_HISTORY_LIMIT', 256)
    hard, marginal = infer_phased_joint_family(*args, parent_origin=origin, posterior=True)
    np.testing.assert_array_equal(hard, expected[0])
    np.testing.assert_array_equal(marginal, expected[1])


def test_four_children_likelihood_sums_each_founder_allele_once():
    calls = np.array([[[0, 1]], [[0, 0]], [[1, 0]], [[1, 1]]], dtype=np.int8)
    pairs = np.array(list(combinations(range(4), 2)))
    freqs, cm, weights, errors = (np.array([x]) for x in (.22, 0., .71, .023))
    switches = np.zeros((4, 0))
    labels = dict(parent_origin=np.array([[0], [-1], [1], [0]]),
                  parent_haplotype=np.array([[1], [1], [0], [1]]),
                  other_parent_haplotype=np.full((4, 1), -1))
    args = calls, pairs, freqs, cm, switches, errors
    hard, marginal = infer_phased_joint_family(*args, weights=weights, posterior=True, **labels)
    expected, emission, _, codes = dense_reference(*args, weights, labels)
    np.testing.assert_allclose(marginal, expected, atol=2e-6)
    compatible = np.all(codes == hard[:, 0], axis=1)
    assert np.any(compatible)
    assert emission[0, compatible].max() == pytest.approx(emission.max(), rel=1e-7, abs=0)


def test_long_fixed_state_interval_retains_early_and_late_evidence():
    n, markers = 3, 1600
    calls = np.zeros((n, markers, 2), dtype=np.int8)
    calls[1:, 1000:] = 1
    pairs = np.array(list(combinations(range(n), 2)))
    hard, posterior = infer_phased_joint_family(calls, pairs, np.full(markers, .5),
                                                np.zeros(markers), 0., .001, posterior=True)
    _, emissions, _, codes = dense_reference(calls[:, [0, -1]], pairs, [.5, .5],
                                             [0., 0.], np.zeros((n, 1)), [.001, .001], [1., 1.], {})
    # With both crossovers and phase switches excluded, one state explains all sites.
    log_evidence = np.array([1000, 600]) @ np.log(emissions)
    mass = np.exp(log_evidence - log_evidence.max())
    expected = np.stack([(mass / mass.sum()) @ (codes == k) for k in range(3)], axis=-1)
    np.testing.assert_allclose(posterior, np.broadcast_to(expected[:, None, :], posterior.shape), atol=2e-6)
    np.testing.assert_array_equal(hard, np.broadcast_to(hard[:, :1], hard.shape))
