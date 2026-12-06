"""Test one-parent sibship deviations at typed, untyped and unresolved loci."""
import unittest

import numpy as np
from snipar.rdr_ibd import Family, Intervals, split_sibship_coverage


def example(size, policy="partial", partial=True):
    kids = tuple(f"kid{n}" for n in range(size))
    origins = {}
    for j, kid in enumerate(kids):
        stop = 2 if partial and j == size - 1 else 3
        origins[kid, "parent", "1"] = Intervals([(0, 1, j % 2), (1, stop, 1 - j % 2)])
    return Family("home", kids, ("parent", "other"), "b", ["parent"], origins,
                  {"1": Intervals([(0, 3, None)])}, 3, policy)


class TestOneParentSibshipOrigins(unittest.TestCase):
    def test_observed_dosage_reconstruction(self):
        # VCF slot changes independently by child. Simulate known maternal or
        # paternal copies identically; the formula uses local origin, not sex.
        for size in (1, 2, 4):
            home = example(size)
            parent = np.array([0., 1.])
            observed = np.arange(size) % 2
            unobserved = (np.arange(size) % 3 == 0).astype(float)
            for locus in (0, 1, 2):
                actual = np.zeros(size)
                for side in range(2):
                    for _, _, z, _ in home.coeff("parent", side, "1", locus, locus + 1):
                        actual += parent[side] * z
                for j, kid in enumerate(home.kids):
                    slot = (j % 2) if locus == 0 else 1 - j % 2
                    for side in range(2):
                        value = observed[j] if side == slot else unobserved[j]
                        for _, _, z, _ in home.coeff(kid, side, "1", locus, locus + 1):
                            actual += value * z
                if locus < 2:
                    expect = observed - parent.mean() + unobserved - unobserved.mean()
                else:
                    child = observed + unobserved
                    expect = child - child.mean()
                np.testing.assert_allclose(actual, expect)

    def test_report_uses_effective_split_and_all_genotyped_siblings(self):
        partial, all_sib, complete = example(2), example(3, "fallback"), example(4, partial=False)
        summary = split_sibship_coverage([partial, all_sib, complete, example(1)])
        self.assertEqual((summary["families"], summary["genotyped_children"],
                          summary["families_with_any_split"]), (3, 9, 2))
        self.assertAlmostEqual(summary["fraction_of_child_map_split"], (2 * 2/3 + 4) / 9)
        self.assertIsNone(split_sibship_coverage([])["fraction_of_child_map_split"])
        with self.assertRaisesRegex(ValueError, "origin coverage is incomplete"):
            example(3, "strict")


if __name__ == "__main__":
    unittest.main()
