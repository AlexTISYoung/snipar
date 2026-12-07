import itertools

import h5py
import numpy as np
import pandas as pd
import pytest

from snipar.gtarray import gtarray
from snipar.robust_transmissions import (flank_transmissions, merge_transmissions,
                                        pack_transmissions, read_transmissions, write_transmissions)
from snipar.slmm import LinearMixedModel


@pytest.mark.parametrize("mother_typed", [True, False])
def test_isolated_duo_needs_origin_and_adjusts_for_untyped_transmission(mother_typed):
    T, A, U, B = np.array(list(itertools.product([0., 1.], repeat=4))).T
    G, parent = T + U, T + A
    double_het = (G == 1) & (parent == 1)
    # Encode the ambiguous posterior mean in double heterozygotes.
    dosage = np.where(double_het, 0.5, U + 0.25)
    genotypes = np.column_stack((G, dosage, parent) if mother_typed else (G, parent, dosage))
    status = [1, 0] if mother_typed else [0, 1]
    g = gtarray(genotypes[..., None], np.arange(len(G)).astype(str), np.array(["s"]),
                num_obs_par_al=np.full((len(G), 1), 3.), par_status=np.tile(status, (len(G), 1)))
    y = 0.2*G + 0.8*(U+B) + 0.7*parent
    model = LinearMixedModel(y, [], varcomps=[1.])
    assert np.isnan(model.robust_est(g, None)[0]).all()
    g.robust_transmissions = T.astype(np.uint8)[:, None]
    beta, cov, se = model.robust_est(g, None)
    design = np.column_stack((G, parent, U, np.ones(len(G))))
    expected = np.linalg.inv(design.T @ design)[0, 0]
    assert beta.item() == pytest.approx(.2)
    assert cov.item() == pytest.approx(expected)
    assert se.item() == pytest.approx(np.sqrt(expected))


def test_unresolved_families_keep_sibling_contrast():
    T, A, U, B = np.array(list(itertools.product([0., 1.], repeat=4))).T
    G, mean = T+U, (T+A+U+B)/2
    ids = np.arange(len(G)).astype(str)
    snp = np.array(["s"])
    g = gtarray(np.column_stack((G, T+A, U+0.25))[..., None], ids, snp,
                par_status=np.tile([0, 1], (len(G), 1)), num_obs_par_al=np.full((len(G), 1), 3.))
    sibs = gtarray(np.column_stack((G, mean))[::-1, :, None], ids[::-1], snp)
    model = LinearMixedModel(.2*G + 1.1*mean, [], varcomps=[1.])
    assert model.robust_est(g, sibs)[0].item() == pytest.approx(.2)


def test_flanking_call_excludes_tested_site_and_does_not_impute_ambiguous_origin():
    parent = np.column_stack(([0, 0, 1, 1, 1], [1, 1, 0, 0, 0]))
    child = np.column_stack(([0, 0, 1, 1, 1], [0, 1, 0, 1, 0]))
    assert flank_transmissions(parent, child, 2)[2] == 1
    child[2] = [0, 1]
    assert flank_transmissions(parent, child, 2)[2] == 0
    child[:, 1] = parent[:, 1]
    assert flank_transmissions(parent, child, 2)[2] == 2


def test_writing_and_reading_real_transmission_rows(tmp_path):
    rng = np.random.default_rng(7341)
    p = rng.integers(0, 2, size=(251, 2), dtype=np.int8)
    child = np.column_stack((rng.integers(0, 2, size=251), p[:, 0]))
    data = np.stack([child, p])
    fams = pd.DataFrame({"single_parent":[True], "has_father":[True],
                         "FATHER_ID":[b"p"], "MOTHER_ID":[b"m"], "IID":[[b"c"]]})
    with h5py.File(tmp_path / "parents.h5", "w") as f:
        f["imputed_par_gts"] = np.zeros((1, 251))
        write_transmissions(f, fams, {b"c":0, b"p":1}, data, 50, .999)
        idx = np.array([150, 12, 1])
        flip = np.array([True, False, True])
        calls = read_transmissions(f, ["c", "c"], ["m", "p"], idx, flip)
        np.testing.assert_array_equal(calls[1], p[idx, 0] ^ flip)
        np.testing.assert_array_equal(calls[0], 2)


def test_merge_unaligned_chunk_boundaries(tmp_path):
    seq = np.array([[0, 1, 2, 1, 0, 1, 3, 2, 0], [1, 0, 3, 2, 0, 0, 2, 1, 0]], dtype=np.uint8)
    slices = (slice(0, 2), slice(2, 7), slice(7, 9))
    paths = []
    for i, sl in enumerate(slices):
        paths.append(tmp_path / f"{i}.h5")
        with h5py.File(paths[-1], "w") as f:
            f["imputed_par_gts"] = seq[:, sl]
            g = f.create_group("robust_transmissions")
            g["ids"] = np.array(["a", "b"], dtype="S")
            g["parent_ids"] = np.array(["x", "y"], dtype="S")
            g["packed"] = pack_transmissions(seq[:, sl])
    with h5py.File(tmp_path / "all.h5", "w") as f:
        f["imputed_par_gts"] = seq
        merge_transmissions(f, paths)
        calls = read_transmissions(f, ["b", "a"], ["y", "x"], np.arange(9), np.zeros(9, bool))
        np.testing.assert_array_equal(calls, seq[::-1])


def test_meta_covariance_matches_dense_gls_with_correlated_strata():
    T, A, U, B = np.array(list(itertools.product([0., 1.], repeat=4))).T
    G, father, mother = T+U, T+A, U+B
    full = np.column_stack((G, father, mother))
    duo = np.column_stack((G, father, U+.25))
    n = len(G)
    ids = np.arange(2*n).astype(str)
    calls = np.concatenate([np.full(n, 2), T]).astype(np.uint8)
    data = gtarray(np.vstack((full, duo))[..., None], ids, np.array(["s"]),
                   num_obs_par_al=np.repeat([4., 3.], n)[:, None],
                   par_status=np.repeat([[0, 0], [0, 1]], n, axis=0),
                   robust_transmissions=calls[:, None])
    rng = np.random.default_rng(4)
    covariate = rng.standard_normal(2*n)
    y = rng.standard_normal(2*n)
    V = np.eye(2*n)
    V[np.arange(n), np.arange(n)+n] = .3
    V[np.arange(n)+n, np.arange(n)] = .3
    grm = (np.ones(n), np.arange(n)+n, np.arange(n))
    model = LinearMixedModel(y, [grm], varcomps=[.3, 1.], covar_X=covariate)
    # The LMM supplies .3 off-diagonals. The diagonal is the residual variance.
    np.testing.assert_allclose(model.V.toarray(), V)
    beta, var, _ = model.robust_est(data, None)
    weights = np.zeros((2*n, 2))
    for i, x in enumerate((full, np.column_stack((G, father, U)))):
        sl = slice(i*n, (i+1)*n)
        x = np.column_stack((x, np.ones(n), covariate[sl]))
        weights[sl, i] = np.linalg.pinv(x)[0]
    cov = weights.T @ V @ weights
    w = np.linalg.solve(cov, np.ones(2))
    assert var.item() == pytest.approx(1/w.sum())
    assert beta.item() == pytest.approx((w @ weights.T @ y)/w.sum())
