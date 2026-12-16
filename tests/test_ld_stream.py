"""Physical windows over a study sample must not depend on genotype batch size."""
import numpy as np
import pytest

from snipar.ld import compute_ld_scores, compute_ld_scores_packed, pack_ld_hardcalls, stream_study_ld


def _run(pos, calls, radius, width):
    chunks = ((pos[i:i + width], calls[i:i + width]) for i in range(0, len(pos), width))
    return np.asarray(list(stream_study_ld(chunks, radius)))


@pytest.mark.parametrize("samples", [4, 64, 67, 151])
def test_study_ld_matches_packed_and_dense(samples):
    rng = np.random.default_rng(1405)
    pos = np.cumsum(rng.integers(0, 4, 533))
    calls = rng.integers(0, 3, (len(pos), samples), dtype=np.int8)
    calls[:310][rng.random((310, samples)) < .19] = -1
    calls[:3] = np.arange(3)[:, None]
    calls[3] = -127
    calls[4, :2], calls[4, 2:] = [0, 1], -1
    n = (calls >= 0).sum(axis=1)
    x = np.maximum(calls, 0)
    mac = np.minimum(x.sum(axis=1), 2*n - x.sum(axis=1))
    ok = (n >= 3) & ((x*x).sum(axis=1)*n > x.sum(axis=1)**2)
    radius = 130
    # SNIPAR's map-based functions use a strict inequality. The physical
    # radius in base pairs includes both endpoints.
    dense = np.where(calls < 0, np.nan, calls)[ok].T
    expected = compute_ld_scores(dense, pos[ok], radius + 1)
    packed = np.empty((ok.sum(), 3, (samples + 63)//64), dtype=np.uint64)
    pack_ld_hardcalls(calls[ok].T, packed)
    np.testing.assert_allclose(compute_ld_scores_packed(packed, pos[ok], radius + 1), expected)
    scores = _run(pos, calls, radius, len(calls))
    np.testing.assert_array_equal(scores[:, 1], mac)
    np.testing.assert_array_equal(np.isfinite(scores[:, 0]), ok)
    np.testing.assert_allclose(scores[ok, 0], expected, atol=1e-12)
    for width in (7, 68, 256):
        np.testing.assert_array_equal(_run(pos, calls, radius, width), scores)


def test_study_ld_signed_contributions_ties_and_gaps():
    calls = np.array([[0, 1, 1], [2, 2, 0], [2, 2, 0], [0, 1, 1]], dtype=np.int8)
    pos = np.array([1, 500001, 500001, 1000002])
    # Corrected r² = -1/2 for the first two sites. The duplicate SNPs each
    # add one to the other. The last SNP is just outside the inclusive radius.
    scores = np.asarray(list(stream_study_ld(zip(np.split(pos, 4), np.split(calls, 4)))))
    np.testing.assert_allclose(scores[:, 0], [0., 1.5, 1.5, 1.], atol=1e-14)
    np.testing.assert_array_equal(_run(pos, calls, 0, 2)[:, 0], [1., 2., 2., 1.])
    assert not list(stream_study_ld([]))


def test_study_ld_input_checks():
    with pytest.raises(ValueError, match="sample count"):
        list(stream_study_ld([([1], [[0, 1]]), ([2], [[0, 1, 2]])]))
    with pytest.raises(ValueError, match="sorted"):
        list(stream_study_ld([([2], [[0, 1]]), ([1], [[1, 2]])]))
    with pytest.raises(ValueError, match="base-pair"):
        list(stream_study_ld([([1.3], [[0, 1, 2]])]))
    with pytest.raises(ValueError, match="hard calls"):
        list(stream_study_ld([([1], [[2, 3, 0]])]))
    with pytest.raises(ValueError, match="radius"):
        list(stream_study_ld([], -1))
