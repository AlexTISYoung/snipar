"""Regression checks for the observed-only joint covariance and tract normalization."""
import tempfile
from pathlib import Path
import unittest

import numpy as np
from scipy import sparse

from snipar.rdr_reml_design import families, prepare
from snipar.rdr_reml_grm import build, load


class TestJointDesign(unittest.TestCase):
    def test_projection_matches_two_arbitrary_parent_completions(self):
        rng = np.random.default_rng(121)
        homes = {
            "sib": (("hiddenA", "hiddenB"), "b1", ["1", "2"]),
            "one": (("M1", "missingF"), "b2", ["3"]),
            "two": (("M2", "missingF"), "b2", ["4"]),
            "trio": (("M3", "F3"), "b3", ["5", "6"]),
            "t1": (("M4", "F4"), "b4", ["7"]),
        }
        ids = np.array([*map(str, range(1, 8)), "M1", "M2", "M3", "F3", "M4", "F4"])
        obs = rng.normal(size=(len(ids), 19))
        G = dict(zip(ids, obs))
        y = {s: np.array([rng.normal(), rng.normal()]) for s in ids[:7]}
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            report = prepare(sparse.csr_matrix(obs @ obs.T), ids, homes, y, p)
            self.assertEqual(report["within_contrasts"], 2)
            self.assertEqual(report["retained_home_means"], 3)
            ordered = np.load(p / "measured_ids.npy")
            T = sparse.load_npz(p / "contrast_map.npz").toarray()
            H = sparse.load_npz(p / "mean_map.npz").toarray()
            proj = np.vstack((np.load(p / "eigenvectors.npy").T @ T, H))
            np.testing.assert_allclose(proj @ proj.T, np.eye(len(proj)), atol=2e-14)
            parents = {s: pp for pp, _, children in homes.values() for s in children}
            with np.load(p / "design.npz") as z:
                R = np.block([[np.diag(z["lam"]), z["DR"]], [z["DR"].T, z["Rm"]]])
                C = np.block([[np.zeros((len(T), len(T))), z["DC"]], [z["DC"].T, z["Cm"]]])
                B = np.zeros_like(R)
                B[len(T) :, len(T) :] = z["Bm"]
                np.testing.assert_allclose(
                    np.vstack((z["Xc"], z["Xm"])),
                    proj @ np.column_stack((np.ones(len(ordered)), [y[s][1] for s in ordered])),
                    atol=1e-14,
                )
            for _ in range(2):
                hidden = {k: rng.normal(size=19) for k in ("hiddenA", "hiddenB", "missingF")}
                genomes = {**G, **hidden}
                M = proj @ np.stack(
                    [(genomes[a] + genomes[b]) / 2 for a, b in map(parents.get, ordered)]
                )
                X = proj @ np.stack(list(map(G.get, ordered)))
                np.testing.assert_allclose(R, X @ X.T, atol=3e-13)
                np.testing.assert_allclose(B, M @ M.T, atol=3e-13)
                np.testing.assert_allclose(C, X @ M.T + M @ X.T, atol=3e-13)

    def test_reversed_duplicate_and_hbd(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            (p / "gen").write_text("id\nA\nB\n")
            (p / "mask").write_text("chrom\tstart_cm\tend_cm\n1\t2\t10\n")
            (p / "hbd").write_text("id\tchrom\tstart_cm\tend_cm\nA\t1\t1\t4\nA\t1\t2\t3\n")
            (p / "seg").write_text(
                "id1\thap1\tid2\thap2\tchrom\tstart_cm\tend_cm\n"
                "B\t0\tA\t1\t1\t0\t7\nA\t1\tB\t0\t1\t3\t9\n"
                "A\t0\tB\t1\t1\t6\t7\n"
            )
            build(p / "gen", p / "seg", p / "mask", p / "hbd", p / "grm")
            K, ids = load(p / "grm")
            np.testing.assert_array_equal(ids, ["A", "B"])
            np.testing.assert_allclose(K.toarray(), [[1.25, 0.5], [0.5, 1]])
