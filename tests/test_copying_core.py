"""Numerical tests on tiny synthetic families. No external data are required."""
from itertools import product
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from snipar.copying import Chromosome, cross_fit, learn_profiles, predict
from snipar.copying import _family
from snipar.copying._donors import _exchange, evidence, paint, refresh


def _synthetic(n=2, pure=False, seed=431):
    m = 64
    ref = np.random.default_rng(seed).integers(0, 2, (m, 8), dtype=np.uint8)
    if pure:
        ref[:, :4], ref[:, 4:] = 0, 1
    h = ref[:, [0, 4, 0, 5, 1, 5, 1, 4][:2*n]].reshape(m, n, 2)
    h[m//2:, 1, 0] = ref[m//2:, 1]
    h[4::5] = 2
    cm = np.arange(m) * 0.01
    return Chromosome(ref, h, np.arange(m)*20000, cm, np.array([cm*0.7, cm*1.3]))


class TestDonors(unittest.TestCase):
    def test_enumerated_path_likelihood_dose_starts(self):
        # Enumerate donor paths and also integrate the possibility of a
        # reset to the same donor, including across entirely masked sites.
        ref = np.array([[0, 1, 1], [1, 1, 0], [0, 0, 1], [1, 0, 0]], np.uint8)
        w = np.array([0.21, 0.44, 0.35])
        rho = refresh([0., 0., 0.9, 1.8])
        zeros, ones = [2, 0, 1, 0], [0, 0, 1, 1]
        mut, err = 0.02, 0.03
        got = paint(ref, rho, zeros, ones, w, mut, err)
        norm, dose, starts = 0., np.zeros(4), np.zeros(3)
        for z in product(range(3), repeat=4):
            marker = np.arange(4)
            prior = np.where(ref[marker, z] == 1, 1-mut, mut)
            e1 = prior * err**np.array(zeros) * (1-err)**np.array(ones)
            e0 = (1-prior) * err**np.array(ones) * (1-err)**np.array(zeros)
            draw = rho * w[list(z)]
            transition = draw + (1-rho) * np.r_[False, np.diff(z) == 0]
            mass = np.prod((e1 + e0) * transition)
            if mass == 0:
                continue
            norm += mass
            np.add.at(starts, list(z), mass * draw / transition)
            dose += mass * e1 / (e1 + e0)
        assert_allclose(got.dose, dose / norm)
        assert_allclose(got.starts, starts / norm)
        assert_allclose(got.score.sum(), np.log(norm))
        assert_allclose(got.score[1], 0., atol=1e-14)

    def test_suffix_exchange_matches_refiltering(self):
        z = _synthetic()
        h = z.sibs[:, 0]
        rho = refresh(z.cm)
        w = np.arange(1., z.ref.shape[1]+1)
        w /= w.sum()
        like, _ = evidence(h == 0, h == 1, 0.0005, 0.0005)
        scores = _exchange(z.ref, rho, w, like)

        def log_likelihood(a):
            return sum(paint(z.ref, rho, x == 0, x == 1, w).score.sum() for x in a.T)

        base = log_likelihood(h)
        for t in (0, 1, 4, 23, 24, 49, len(h)-1):
            exchanged = h.copy()
            exchanged[t:] = h[t:, ::-1]
            assert_allclose(scores[t], log_likelihood(exchanged)-base, atol=1e-10)


class TestInheritance(unittest.TestCase):
    def test_dense_recursion_and_sampled_paths(self):
        # Independent dense recursion for the 16-state pair model.
        rng = np.random.default_rng(384)
        st = _family.layout(2)
        e = 0.2 + rng.random((3, 18))
        dose = rng.random(e.shape)
        sw = np.array([[0., 0.], [0.2, 0.02], [0.3, 0.22]])
        sex = np.array([[0., 7., 9.], [0., 2., 6.]])
        got = _family.smooth(e, dose, sex, sw, rng.random((20000, 3)))
        delta = np.arange(16)[:, None] ^ np.arange(16)
        edge, emit = [], e[:, st.code].prod(2)
        f = [emit[0] / 16]
        for t in (1, 2):
            # Relative status toggles if exactly one of the two
            # independently transmitted haplotypes changes.
            r = 0.5 * (1 - np.exp(-0.04 * (sex[:, t] - sex[:, t-1])))
            mat = np.ones((16, 16))
            for j, p in enumerate(np.r_[r, sw[t]]):
                mat *= np.where(delta & (1 << j), p, 1-p)
            edge.append(mat)
            f.append((f[-1] @ mat) * emit[t])
        norm = f[-1].sum()
        assert_allclose(got.ll, np.log(norm))
        right = np.ones(16)
        for t in (2, 1, 0):
            mass = f[t] * right / norm
            assert_allclose(got.side[t], mass @ (1-st.slot))
            ibd = np.bincount(st.sharing[:, 0], mass)
            assert_allclose(got.ibd[t, 0], ibd)
            by_parent = dose[t, st.code].reshape(16, 2, 2)
            assert_allclose(got.parent[t], mass @ by_parent.sum(2))
            child = np.take_along_axis(by_parent, st.trans, axis=2).sum(1)
            assert_allclose(got.child[t], mass @ child)
            empirical = np.bincount(got.sample[:, t], minlength=16) / len(got.sample)
            assert_allclose(empirical, mass, atol=0.012)
            if t:
                pair = f[t-1][:, None] * edge[t-1] * (right * emit[t]) / norm
                for j in range(2):
                    expected = pair[(delta & (4 << j)) > 0].sum()
                    assert_allclose(got.change[t, j], expected)
                right = edge[t-1] @ (right * emit[t])

    def test_joint_dosages_and_prior_ablation(self):
        z = _synthetic()
        options = dict(paths=16, seed=1947, rate=0., switch=0.)
        updated = predict(z, **options)
        prior = predict(z, replace_prior=False, **options)
        assert_array_equal(updated.child, prior.child)
        assert_array_equal(updated.parent, prior.parent_updated)
        assert_array_equal(prior.parent, updated.parent_prior)
        assert_allclose(updated.total, updated.parent.sum(1))
        masked = z.sibs[:, 0, 0] == 2
        # The crossover reveals a copy otherwise missing on the left.
        # This intervention changes parent dosage even at masked sites.
        self.assertGreater(np.max(np.abs(updated.total - prior.total)[masked]), 0.1)
        expected = z.ref[:, [0, 4]].sum(1)
        assert_allclose(updated.child[masked, 0], expected[masked], atol=0.05)
        first_pass = predict(z, paths=0, rate=0., switch=0.)
        assert_allclose(first_pass.parent, updated.transmitted_parent)
        assert_allclose(first_pass.child, updated.transmitted_child)

    def test_conditional_against_research_fixture(self):
        # Three masked markers per family, evaluated by many_copy.fit in
        # the independent C++ research implementation. The columns are
        # father, mother, first child and sum with the donor prior retained.
        expected = {
            2: [[0.64087212, 0.76869647, 0.90782102, 1.25965297],
                [0.80655376, 1.04966052, 0.86756241, 1.85621428],
                [1.17112934, 1.15157308, 0.79835934, 2.32270241]],
            3: [[0.90217476, 0.92542861, 1.13353806, 1.82760337],
                [0.86164199, 0.90602151, 0.82915660, 1.76766351],
                [1.13483764, 1.18531746, 0.77474589, 2.32015510]],
            4: [[0.33865130, 0.43537180, 0.50460955, 0.77402310],
                [0.46715019, 0.64079089, 0.69119794, 1.10794108],
                [1.55788659, 1.54122328, 1.67082262, 3.09910988]],
        }
        for n, reference in expected.items():
            with self.subTest(n=n):
                rng = np.random.default_rng(23)
                ref = rng.integers(0, 2, (50, 22), dtype=np.uint8)
                h = rng.integers(0, 2, (50, n, 2), dtype=np.uint8)
                h[4::5] = 2
                cm = np.arange(50) * 0.123
                z = Chromosome(ref, h, cm*1e6, cm, np.array([0.7*cm, 1.3*cm]))
                w = rng.random((2, 22))
                w /= w.sum(1, keepdims=True)
                out = predict(z, w, paths=6, seed=7193)
                tested = np.column_stack([out.parent, out.child[:, 0], out.parent_prior.sum(1)])
                assert_allclose(tested[[4, 19, 44]], reference, rtol=0., atol=1e-7)

    def test_two_to_four_children_phase_and_ibd(self):
        w = np.repeat(np.eye(2) / 4, 4, axis=1)
        for n in (2, 3, 4):
            with self.subTest(n=n):
                z = _synthetic(n, pure=True)
                z.sibs[16:32, 1] = z.sibs[16:32, 1, ::-1]
                out = predict(z, w, passes=2, switch=0.02, order_log_odds=12.)
                assert_allclose(out.child, 1., atol=0.01)
                assert_allclose(out.parent[:, 0], 0., atol=0.01)
                assert_allclose(out.parent[:, 1], 2., atol=0.01)
                self.assertEqual(out.ibd.shape, (64, n*(n-1)//2, 3))
                assert_allclose(out.ibd.sum(2), 1.)
                called = z.sibs[:, 0, 0] != 2
                assert_array_equal(out.swap[called, 1], ((np.arange(64)//16) == 1)[called])
                self.assertGreater(out.paternal_slot0[8, 1], 0.99)
                self.assertLess(out.paternal_slot0[23, 1], 0.01)


class TestProfiles(unittest.TestCase):
    def test_shared_is_pooled(self):
        z = _synthetic()
        w = np.repeat(np.eye(2) / 4, 4, axis=1)
        pooled = predict(z, w, shared=True)
        uniform = predict(z)
        assert_allclose(pooled.parent, uniform.parent)
        assert_allclose(pooled.switch_probability, uniform.switch_probability)

    def test_holdout_cannot_change_own_profile(self):
        z = {1: _synthetic(seed=67), 2: _synthetic(pure=True), 3: _synthetic(pure=True)}
        labels = ['A', 'A', 'B', 'B']
        o, p = cross_fit(z, labels, return_profiles=True)
        z[1] = _synthetic(seed=287)
        _, q = cross_fit(z, labels, return_profiles=True)
        self.assertEqual(p[1].training, (2, 3))
        assert_array_equal(p[1].weights, q[1].weights)
        assert_allclose(p[1].weights.sum(1), 1.)
        self.assertGreater(p[1].mixture[0, 0], 0.99)
        self.assertGreater(p[1].mixture[1, 1], 0.99)
        self.assertEqual(o[1].child.shape, (64, 2))
        with self.assertRaises(ValueError):
            p[1].predict(2, z[2])

    def test_realign_and_holdout_settings(self):
        z = _synthetic()
        fit = learn_profiles({3: _synthetic(seed=55)}, switch=0.075, rate=15.,
                             mutation=0.003, error=0.01, recurrence=False)
        direct = predict(z, switch=0.075, rate=15., mutation=0.003, error=0.01)
        trained = fit.predict(1, z)
        assert_allclose(trained.child, direct.child)
        assert_allclose(trained.parent, direct.parent)
        second = fit.predict(1, z, passes=2)
        aligned = fit.predict(1, z, initial_swap=direct.swap)
        assert_allclose(second.parent, aligned.parent)
        assert_allclose(second.paternal_slot0, aligned.paternal_slot0)

    def test_invalid_inputs(self):
        z = _synthetic()
        for bad in [dict(switch=-1), dict(paths=-1), dict(passes=3),
                    dict(rate=-4), dict(weights=np.zeros((2, 8)))]:
            with self.assertRaises(ValueError):
                predict(z, **bad)
        with self.assertRaises(ValueError):
            cross_fit({1: z})
        with self.assertRaises(ValueError):
            learn_profiles({1: z}, [0, 1])
        with self.assertRaises(ValueError):
            Chromosome(z.ref, z.sibs, z.bp[::-1], z.cm, z.sex)
        z.sibs[0, 0, 0] = 2
        with self.assertRaises(ValueError):
            predict(z)


if __name__ == "__main__":
    unittest.main()
