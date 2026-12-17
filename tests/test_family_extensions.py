"""Synthetic reference calculations for the three family extensions."""

from itertools import product
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from snipar.copying import (
    Chromosome,
    eight_state_sum,
    local_ancestry,
    predict_cousins,
    select_model,
    selection_score,
)
from snipar.copying.cousin import _contrast_weights
from snipar.copying.selection import LocalAncestry
from snipar.ibd_phased import infer_phased_pair


class TestEightState(unittest.TestCase):
    def test_enumerate_parents(self):
        # All 16 observations x 8 transmission states x 16 sets of parents.
        rng = np.random.default_rng(622)
        calls = np.array(list(product([0, 1], repeat=4))).reshape(16, 2, 2)
        f = rng.uniform(0.003, 0.997, 16)
        f[0], f[-1] = 0.0, 1.0
        e = rng.uniform(0.001, 0.02, (2, 16))
        weights = rng.random(16)
        weights[:2] = [0.0, 1.0]
        like = np.zeros((16, 8))
        moment = np.zeros_like(like)
        for t, obs in enumerate(calls):
            for s in range(8):
                for x in product([0, 1], repeat=4):
                    p = f[t] ** sum(x) * (1.0 - f[t]) ** (4 - sum(x))
                    for k in range(2):
                        second = k if s & (2 >> k) else k + 2
                        p *= e[0, t] if obs[0, k] != x[k] else 1.0 - e[0, t]
                        p *= e[1, t] if obs[1, k ^ (s >> 2)] != x[second] else 1.0 - e[1, t]
                    like[t, s] += p
                    moment[t, s] += p * sum(x)
        means = moment / like
        prior = rng.dirichlet(np.ones(8), 16)

        def normalize(p):
            return p / p.sum(axis=1, keepdims=True)

        counts = np.eye(3)[[0, 1, 1, 2, 0, 1, 1, 2]]
        ld = normalize(prior * like ** weights[:, None])
        full = normalize(prior * like)
        fixed = full * (((ld @ counts) / (full @ counts)) @ counts.T)
        actual = eight_state_sum(calls.transpose(1, 0, 2), f, ld, weights=weights, allele_error=e)
        for result, post in [
            (actual.direct, ld),
            (actual.same_counts, fixed),
            (actual.restored, full),
        ]:
            assert_allclose(result, (means * post).sum(axis=1), atol=1.0e-12, rtol=0)
        assert_allclose(actual.restored_prob, full @ counts, atol=1.0e-12)

    def test_refit_focal_weight_in_snipar(self):
        rng = np.random.default_rng(534)
        n = 11
        h = rng.integers(2, size=(2, n, 2)).astype(float)
        h[0, 1, 0], h[1, 3, 1] = -1, np.nan
        f = rng.uniform(0.1, 0.8, n)
        cm = np.arange(n) * 0.17
        w = rng.uniform(0.1, 0.9, n)
        w[0] = 0

        def fit(weights):
            return infer_phased_pair(h, f, cm, 0.01, 0.003, weights=weights)

        post = fit(w).state_posterior
        result = eight_state_sum(h, f, post, weights=w, allele_error=0.003)
        for t in range(n):
            replace = w.copy()
            replace[t] = 1.0
            assert_allclose(result.restored_prob[t], fit(replace).ibd_posterior[t], atol=1.0e-12)
        with self.assertRaises(ValueError):
            eight_state_sum(h, f, post * 0.5)

    def test_phase_determines_which_allele_is_shared(self):
        h = np.array([[[0, 1], [0, 1]], [[0, 1], [0, 1]]])
        result = eight_state_sum(h, [0.3, 0.3], np.eye(8)[[1, 2]], allele_error=1.0e-8)
        assert_allclose(result.direct, [1.3, 2.3], atol=1.0e-6)
        assert_allclose(result.direct, result.restored)


class TestCousins(unittest.TestCase):
    def setUp(self):
        cm = np.array(
            [
                2.743538276302865,
                5.913034071741127,
                7.538992023647193,
                11.601342865054855,
                13.518131594197923,
            ]
        )
        ref = np.array(
            [
                [0, 1, 0, 1, 1, 1, 0, 1],
                [1, 1, 0, 0, 1, 1, 0, 1],
                [0, 1, 1, 1, 1, 1, 1, 0],
                [0, 1, 0, 1, 1, 1, 0, 0],
                [0, 0, 1, 0, 0, 1, 0, 0],
            ]
        )
        h = np.array(
            [[1, 0, 1, 0], [1, 1, 1, 0], [2, 2, 2, 2], [1, 0, 0, 0], [1, 1, 1, 1]]
        ).reshape(5, 2, 2)
        self.c = Chromosome(ref, h, np.arange(5), cm, np.array([0.85 * cm, 1.15 * cm]))
        self.a = np.array(
            [[0, 1, 1, 0], [1, 1, 0, 1], [0, 0, 1, 1], [1, 0, 0, 0], [0, 1, 0, 1]]
        ).reshape(5, 2, 2)

    def test_reference_smoother(self):
        # Independent unblocked C++ implementation of the 1,024 states
        # and its flanking-contrast readout. Marker index 2 is off array.
        fit = predict_cousins(self.c, self.a)
        assert_allclose(
            fit.parent,
            [
                [1.01684966558, 0.98870020599],
                [1.44962090335, 1.43848638517],
                [1.34397580396, 1.35467865527],
                [0.62268673423, 0.61475585994],
                [1.77810155433, 1.74618234928],
            ],
            atol=1.0e-10,
            rtol=0,
        )
        assert_allclose(fit.child[2], [1.46120129275, 1.19271116236], atol=1.0e-10, rtol=0)
        assert_allclose(
            fit.contrast,
            [2.01462786165, 2.88194738759, 2.71063467204, 1.25009022508, 3.51953233392],
            atol=1.0e-10,
            rtol=0,
        )
        self.assertAlmostEqual(fit.p_first_paternal, 0.5071169102614862, places=11)
        self.assertFalse(np.allclose(fit.visible, fit.total))
        self.assertFalse(np.allclose(fit.contrast, fit.total))

    def test_relabeling(self):
        c, a = self.c, self.a
        fit = predict_cousins(c, a, order_log_odds=0.5)
        swap = predict_cousins(c, a[:, ::-1, ::-1], order_log_odds=-0.5)
        assert_allclose(fit.p_first_paternal, 1 - swap.p_first_paternal)
        for x, y in zip(fit[:-1], swap[:-1]):
            assert_allclose(x, y, atol=1.0e-12)
        other = Chromosome(1 - c.ref, np.where(c.sibs == 2, 2, 1 - c.sibs), c.bp, c.cm, c.sex)
        comp = predict_cousins(other, 1 - a, order_log_odds=0.5)
        assert_allclose(fit.contrast, 4.0 - comp.contrast, atol=1.0e-12)
        assert_allclose(fit.child, 2.0 - comp.child, atol=1.0e-12)
        assert_allclose(fit.parent, 2.0 - comp.parent, atol=1.0e-12)
        with self.assertRaises(ValueError):
            predict_cousins(c, c.sibs)

    def test_contrast_matches_constrained_solution(self):
        rng = np.random.default_rng(715)
        for _ in range(20):
            q0, q1, t0, t1 = rng.dirichlet(np.ones(5))[:4]
            q, t = np.array([q0, q1]), np.array([t0, t1])
            g = 1.0 - q - t
            mat = np.eye(2) - np.outer(t, t)
            kkt = np.block([[mat, g[:, None]], [g[None, :], np.zeros((1, 1))]])
            exact = np.linalg.solve(kkt, np.r_[q, 0.0])[:2]
            assert_allclose(_contrast_weights(q0, q1, t0, t1), exact, atol=1.0e-12)
        assert_allclose(_contrast_weights(0.0, 0.0, 1.0, 0.0), 0.0)


class TestSelection(unittest.TestCase):
    def test_source_and_missing_windows(self):
        cm = np.repeat(np.arange(6) * 2.0, 8) + np.tile(np.arange(8) * 0.1, 6)
        ref = np.tile([0, 0, 1, 1], (len(cm), 1))
        for n in [2, 3, 4]:
            h = np.tile([0, 1], (len(cm), n, 1))
            h[:8] = 0
            h[16:24] = 2
            h[24:32] = 1
            h[32:, 1, :] = [1, 0]
            c = Chromosome(ref, h, np.arange(len(cm)), cm, np.stack([cm, cm]))
            r = local_ancestry(c, [0, 1], minimum=8)
            assert_array_equal(r.win, [0, 1, 3, 4, 5])
            assert_allclose(r.source, [0, 0.5, 1, 0.5, 0.5], atol=1.0e-9)
            assert_allclose(r.unlike, [0, 1, 0, 1, 1], atol=1.0e-9)
            assert_array_equal(r.heterozygosity, [0, 1, 0, 1, 1])
            reverse = local_ancestry(c, [1, 1, 0, 0], minimum=8)
            assert_allclose(reverse.source, 1.0 - r.source, atol=1.0e-12)
            with self.assertRaises(ValueError):
                local_ancestry(c, [1, 1], minimum=8)

    def test_orientation_likelihood(self):
        # Deterministic source panels make the copying increments single
        # marker likelihoods. Enumerate both orientations at every site.
        cm = np.arange(4) * 0.2
        ref = np.tile([0, 0, 1, 1], (4, 1))
        h = np.array([[0, 1], [2, 2], [1, 0], [1, 1]])
        c = Chromosome(ref, np.stack([h, h], axis=1), np.arange(4), cm, np.stack([cm, cm]))
        sw = np.repeat(np.array([0.0, 0.1, 0.2, 0.3])[:, None], 2, axis=1)
        fit = local_ancestry(c, [0, 1], minimum=3, mutation=0.04, error=0.05, switch=sw)
        mismatch = 0.04 * 0.95 + 0.96 * 0.05
        scores = []
        for pair in [[0, 0], [0, 1], [1, 1]]:
            total = 0.0
            for path in product([0, 1], repeat=4):
                p = 0.5
                for t, flip in enumerate(path):
                    if t:
                        p *= sw[t, 0] if flip != path[t - 1] else 1.0 - sw[t, 0]
                    if h[t, 0] != 2:
                        for j in [0, 1]:
                            p *= mismatch if h[t, j] != pair[j ^ flip] else 1.0 - mismatch
                total += p
            scores.append(total)
        prob = np.array(scores) ** 0.55 * [1.0, 2.0, 1.0]
        prob /= prob.sum()
        assert_allclose(fit.source, [prob[2] + 0.5 * prob[1]], atol=1.0e-12)
        assert_allclose(fit.unlike, [prob[1]], atol=1.0e-12)

    @staticmethod
    def windows(seq, ids=None):
        v = np.asarray(seq)
        bins = np.arange(len(v)) if ids is None else np.asarray(ids)
        return LocalAncestry(bins, v, np.zeros_like(v), np.zeros_like(v))

    def test_center_globally_pair_locally(self):
        training = {
            1: self.windows([0.0, 0.0, 1.0], [1, 2, 5]),
            2: self.windows([1.0, 1.0, 0.0], [0, 1, 3]),
        }
        val = selection_score(training, held_out=3)
        assert_allclose([val.lag, val.mean], [0.25, 0.5])
        with self.assertRaises(ValueError):
            selection_score(training, held_out=1)
        with self.assertRaises(ValueError):
            selection_score({1: self.windows([0.0, 1.0, 1.0, 1.0], [0, 2, 5, 9])}, held_out=2)

    def test_matched_controls(self):
        def train(v):
            return {1: self.windows(v)}

        def score(v):
            return selection_score(train(v), held_out=2)

        controls = {k: [score(np.full(8, k / 2)) for _ in range(19)] for k in range(3)}

        def decide(v):
            return select_model(train(v), held_out=2, controls=controls)

        self.assertIs(decide([0.0] * 8).shared, True)
        self.assertIs(decide([0.5] * 8).shared, False)
        self.assertEqual(decide([0.25] * 8).model, "defer")
        mixed = [0.0] * 4 + [1.0] * 4
        local = decide(mixed)
        self.assertIsNone(local.shared)
        self.assertEqual(local.model, "local")
        self.assertEqual(local.nearest, 1)
        self.assertAlmostEqual(local.p, 0.05)
        # Retain ties and use the largest rank across the three groups.
        controls[2][0] = score(mixed)
        result = decide(mixed)
        self.assertAlmostEqual(result.p, 0.1)
        self.assertEqual(result.model, "separate")
        controls[2].pop()
        with self.assertRaises(ValueError):
            decide(mixed)


if __name__ == "__main__":
    unittest.main()
