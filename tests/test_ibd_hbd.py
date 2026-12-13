"""Independent, labelled parental-copy calculations for the family HBD HMM."""
from itertools import combinations, product

import numpy as np
import pytest

from snipar.ibd_hbd import PARTITIONS, infer_hbd_family, partition_prior
from snipar.ibd_phased import infer_phased_pair


def enumerate_locus(calls, typed, p, err, prior, phased):
    """Enumerate absolute transmissions and true ancestral alleles without using HMM states."""
    truth = np.zeros(9)
    parent_slots = [i for i in range(2) if typed[i]]
    for partition, mass in zip(PARTITIONS, prior):
        groups = 1 + max(partition)
        for alleles in product(range(2), repeat=groups):
            theta = p ** sum(alleles) * (1 - p) ** (groups - sum(alleles))
            copies = [alleles[k] for k in partition]
            parents = [(0, 1), (2, 3)]
            missing = [j for i in range(2) if not typed[i] for j in parents[i]]
            dose = 2 * sum(copies[j] for j in missing) / len(missing) if missing else 0.0
            for i, j, k, l in product(range(2), repeat=4):
                people = [(i, 2 + j), (k, 2 + l)] + [parents[q] for q in parent_slots]
                # Independently average the two possible phase orders for each person.
                pr = mass * theta / 16.0
                for gt, (u, v) in zip(calls, people):

                    def likelihood(a, b):
                        return (err if a != copies[u] else 1 - err) * (err if b != copies[v] else 1 - err)

                    if phased:
                        pr *= 0.5 * (likelihood(*gt) + likelihood(*gt[::-1]))
                    else:
                        pr *= sum(likelihood(a, gt - a) for a in range(2) if 0 <= gt - a <= 1)
                t = int(i == k) + int(j == l)
                f = [float(partition[u] == partition[v]) for u, v in people[:2]]
                r = 0.5 * sum(partition[u] == partition[v] for u in people[0] for v in people[1])
                labels = set(partition[u] for pair in people for u in pair)
                physical = set(u for pair in people for u in pair)
                unseen = (
                    2 * sum(partition[u] not in labels for u in missing) / len(missing)
                    if missing
                    else 0.0
                )
                truth += pr * np.r_[np.eye(3)[t], f, r, dose, unseen, len(physical)]
    return truth / truth[:3].sum()


@pytest.mark.parametrize("typed", [(False, False), (False, True), (True, False), (True, True)])
@pytest.mark.parametrize("phased", [True, False])
def test_one_marker_matches_absolute_transmissions(typed, phased):
    g = np.array([[[1, 0]], [[1, 1]], [[0, 1]], [[1, 1]]])
    if not phased:
        g = g.sum(axis=2)
    pi = partition_prior(0.24, 0.12, 0.035)
    p, err = 0.23, 0.015
    truth = enumerate_locus(g[[True, True, *typed], 0], typed, p, err, pi, phased)
    fit = infer_hbd_family(
        g[:2],
        [[0, 1]],
        [p],
        [1.0],
        father=g[2] if typed[0] else None,
        mother=g[3] if typed[1] else None,
        prior=pi,
        allele_error=err,
    )
    observed = np.r_[
        fit.ibd_posterior[0, 0],
        fit.autozygosity[:, 0],
        fit.relatedness[0, 0],
        fit.dosage[0] if not all(typed) else 0.0,
        fit.unobserved[0],
        fit.observed[0],
    ]
    np.testing.assert_allclose(observed, truth, rtol=1e-6, atol=1e-7)
    assert fit.hard_ibd[0, 0] == np.argmax(truth[:3])


def test_checkpoint_and_anchor_invariance_in_three_sibs():
    rng = np.random.default_rng(4760)
    children = rng.integers(0, 2, (3, 11, 2))
    father = rng.integers(0, 2, (11, 2))
    child_pairs = np.array(list(combinations(range(3), 2)))
    children[0, 5, :] = -1
    kwargs = dict(
        freqs=rng.uniform(0.1, 0.9, 11),
        genetic_map=np.cumsum(rng.random((2, 11)) * 3, axis=1),
        father=father,
        switches=np.array([[0.013], [0.031], [0.003], [0.004]]),
        weights=rng.uniform(0.08, 1, 11),
        allele_error=0.004,
    )
    a = infer_hbd_family(children, child_pairs, **kwargs, block_size=1)
    b = infer_hbd_family(children, child_pairs, **kwargs, block_size=11)
    for x, y in zip(a, b):
        np.testing.assert_allclose(x, y, atol=1.0e-9)
    perm = np.array([1, 2, 0])
    kwargs["switches"] = kwargs["switches"][[1, 2, 0, 3]]
    c = infer_hbd_family(children[perm], np.argsort(perm)[child_pairs], **kwargs)
    np.testing.assert_allclose(c.autozygosity, a.autozygosity[perm], atol=1.0e-7)
    for field in ("ibd_posterior", "relatedness", "dosage", "observed", "unobserved"):
        np.testing.assert_allclose(getattr(c, field), getattr(a, field), atol=1.0e-7)
    assert np.isnan(a.dosage[5])


def test_autozygous_and_physical_sharing_are_different():
    # Given a single lineage, R=2 even when physical transmissions differ.
    pi = np.zeros(len(PARTITIONS))
    pi[PARTITIONS.index((0, 0, 0, 0))] = 1.0
    result = infer_hbd_family(np.ones((2, 3, 2)), [[0, 1]], [0.3, 0.4, 0.1], [0.0, 1.0, 1.0], prior=pi)
    np.testing.assert_allclose(result.autozygosity, 1.0)
    np.testing.assert_allclose(result.relatedness, 2.0)
    np.testing.assert_allclose(result.ibd_posterior[0], np.tile([0.25, 0.5, 0.25], (3, 1)))
    np.testing.assert_allclose(result.unobserved, 0.0)
    assert np.all(result.observed >= 2)


def test_no_background_sharing_recovers_ordinary_pair_phased_posteriors():
    rng = np.random.default_rng(934)
    calls = rng.integers(0, 2, (2, 17, 2), dtype=np.int8)
    p = rng.uniform(0.1, 0.9, 17)
    cm = np.cumsum(rng.random(17))
    weights = rng.uniform(0.1, 1.0, 17)
    switch = 0.002 * (calls[:, 1:, 0] != calls[:, 1:, 1])
    fit = infer_hbd_family(
        calls,
        [[0, 1]],
        p,
        cm,
        prior=partition_prior(0.0, 0.0, 0.0),
        weights=weights,
        switches=switch,
        allele_error=0.002,
    )
    np.testing.assert_array_equal(fit.autozygosity, 0.0)
    np.testing.assert_allclose(fit.ibd_posterior[0] @ [0.0, 0.5, 1.0], fit.relatedness[0], atol=1.0e-7)
    old = infer_phased_pair(calls, p, cm, switch, 0.002, weights=weights)
    np.testing.assert_allclose(fit.ibd_posterior[0], old.ibd_posterior, atol=1.0e-6)


def test_four_sibling_joint_mode_and_validation():
    rng = np.random.default_rng(9)
    calls = rng.integers(0, 3, (4, 7))
    pairs = np.array(list(combinations(range(4), 2)))
    possible = {
        tuple(sum(u == v for u, v in zip(x[i], x[j])) for i, j in pairs)
        for x in product(list(product(range(2), repeat=2)), repeat=4)
    }
    fit = infer_hbd_family(calls, pairs, np.full(7, 0.42), range(7))
    assert all(tuple(y) in possible for y in fit.hard_ibd.T)
    np.testing.assert_allclose(fit.ibd_posterior.sum(axis=2), 1.0, atol=1.0e-7)
    for opt in (dict(weights=[1.1] * 7), dict(prior=[0.3] * 15), dict(switches=0.02), dict(block_size=0)):
        with pytest.raises(ValueError):
            infer_hbd_family(calls, pairs, np.full(7, 0.42), range(7), **opt)
    with pytest.raises(ValueError):
        partition_prior(0.5, 0.5, 0.5)
