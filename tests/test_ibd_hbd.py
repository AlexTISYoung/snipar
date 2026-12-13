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


@pytest.mark.parametrize("split", [False, True])
def test_no_background_sharing_recovers_ordinary_pair_phased_posteriors(split):
    rng = np.random.default_rng(934)
    calls = rng.integers(0, 2, (2, 17, 2), dtype=np.int8)
    p = rng.uniform(0.1, 0.9, 17)
    cm = np.cumsum(rng.random(17))
    if split:
        cm = np.vstack((cm, np.cumsum(8*rng.random(17))))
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


@pytest.mark.parametrize("typed", [(False, False), (True, False), (False, True), (True, True)])
def test_labeled_copies_in_every_partition(typed):
    """Recover every output from literal sets of physical and ancestral copies."""
    from snipar.ibd_hbd import _structure

    state = _structure(2, True, typed)
    for h, calls in enumerate(state.picks):
        left, right = calls[:2], calls[2:4]
        physical = set(calls)
        shared = len(set(left) & set(right))
        assert state.transmissions[state.classes[h], 0] == shared
        assert state.observed[h] == len(physical)
        if not any(typed):
            assert len(physical) == 4-shared
        for p, labels in enumerate(PARTITIONS):
            matches = sum(labels[i] == labels[j] for i in left for j in right)
            j = h * len(PARTITIONS) + p
            assert state.r[j, 0] == matches >= shared
            assert list(state.f[j]) == [labels[a] == labels[b] for a,b in (left,right)]
            # A missing physical copy can have a known ancestral allele.
            known = {labels[i] for i in physical}
            assert state.missing[h, p] == sum(state.untyped[i] for i in range(4) if labels[i] not in known)
            assert state.dosage[p].sum() == (0 if all(typed) else 2)


@pytest.mark.parametrize("phased", [True, False])
def test_long_flat_map_against_static_pedigree(phased):
    """Conflicting evidence on opposite sides of a plateau can exhaust float64."""
    length, err = 1001, .001
    calls = np.zeros((4, length, 2), np.int8)
    calls[1, length//2:, 0] = 1
    calls[2, :, 0] = 1
    if not phased:
        calls = calls.sum(axis=2)
    fit = infer_hbd_family(
        calls[:2], [[0,1]], np.full(length,.5), np.zeros(length),
        father=calls[2], mother=calls[3], switches=0. if phased else None,
        allele_error=err, block_size=57,
    )
    # No crossovers, ancestry renewal or switches. Integrate directly
    # over fixed inheritance, phase and the parental identity partition,
    # but draw the allele independently at every marker.
    logs, stats = [], []
    sites = calls[:, [0,-1]].swapaxes(0,1)
    for labels, prior in zip(PARTITIONS, partition_prior()):
        alleles = np.array(list(product(range(2), repeat=1+max(labels))))[:, labels]
        for a,b,c,d in product(range(2), repeat=4):
            copies = np.array([[a, 2+b], [c, 2+d], [0,1], [2,3]])
            shared = int(a==c) + int(b==d)
            auto = [int(labels[i]==labels[j]) for i,j in copies[:2]]
            relationship = sum(labels[i]==labels[j] for i in copies[0] for j in copies[1])/2
            state = np.r_[np.eye(3)[shared], auto, relationship]
            gt = alleles[:,copies]
            if phased:
                for order in product(range(2), repeat=4):
                    h = gt.copy()
                    rev = np.array(order, dtype=bool)
                    h[:,rev] = h[:,rev,::-1]
                    errors = (h[None] != sites[:,None]).sum(axis=(2,3))
                    site = ((err**errors)*(1-err)**(8-errors)).mean(axis=1)
                    logs.append(np.log(prior) + np.log(site) @ [length//2, length-length//2])
                    stats.append(state)
            else:
                x, y = gt[None,:,:,0], gt[None,:,:,1]
                px = np.where(x==1, 1-err, err)
                py = np.where(y==1, 1-err, err)
                v = np.where(sites[:,None]==0, (1-px)*(1-py),
                             np.where(sites[:,None]==2, px*py, px*(1-py)+py*(1-px)))
                site = v.prod(axis=2).mean(axis=1)
                logs.append(np.log(prior)+np.log(site) @ [length//2, length-length//2])
                stats.append(state)
    w = np.exp(np.asarray(logs)-max(logs))
    expected = w @ np.array(stats)/w.sum()
    observed = np.column_stack((fit.ibd_posterior[0],fit.autozygosity.T,fit.relatedness[0]))
    np.testing.assert_allclose(observed,np.broadcast_to(expected,observed.shape),atol=1.e-6)


@pytest.mark.parametrize("typed", [False, True])
def test_log_recursion_preserves_homolog_labels_and_ancestral_moments(monkeypatch, typed):
    import snipar.ibd_hbd as model
    rng = np.random.default_rng(8046)
    x = rng.integers(2,size=(2,21,2))
    p = rng.integers(2,size=(21,2)) if typed else None
    cm = rng.uniform(0,.5,(2,21)).cumsum(1)
    cm[0, 3:10] = cm[0, 2]
    args = x, [[0,1]], np.full(21,.27), cm
    kwargs = dict(father=p, renewal_map=np.arange(21.)*.08, prior=partition_prior(.04,.009,0.))
    ordinary = infer_hbd_family(*args, **kwargs)
    native = model._smooth
    monkeypatch.setattr(model,"_smooth",lambda *v: native(*v[:-1], True))
    stable = infer_hbd_family(*args, **kwargs)
    for key in ordinary._fields[1:]:
        np.testing.assert_allclose(getattr(ordinary,key),getattr(stable,key),atol=1.e-6)
