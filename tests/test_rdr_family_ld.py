"""Verify local transmission LD independently of the streaming algorithm."""
import numpy as np
import pytest
from scipy.sparse import coo_matrix

from snipar.rdr_family_ld import family_ld_scores, stream_family_ld


def direct_ld(z, blocks, pos, radius):
    """Dense oracle using the explicitly excluded same-pedigree moment."""
    z = z.astype(np.float64)
    support = np.zeros(len(z), dtype=int)
    u = (z @ z.T) ** 2
    for group in np.unique(blocks):
        d = z[:, blocks == group]
        u -= (d @ d.T) ** 2
        support += (d != 0).any(axis=1)
    ok = support >= 2
    den = np.sqrt(np.diag(u)[ok])
    scores = np.full(len(z), np.nan)
    window = abs(pos[ok, None] - pos[None, ok]) <= radius
    scores[ok] = (window * u[np.ix_(ok, ok)] / den[:, None] / den[None, :]).sum(axis=1)
    return scores, support


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_ld_matches_direct_cross_pedigree_product_and_tile_splits(dtype):
    rng = np.random.default_rng(123)
    blocks = rng.permutation(np.repeat(["aa", "xy", "b", "c", "d"], [2, 4, 1, 2, 17]))
    z = rng.normal(size=(297, len(blocks))).astype(dtype)
    z[rng.random(z.shape) < 0.74] = 0
    z[:2] = 0
    z[1, blocks == "d"] = 1
    pos = rng.integers(0, 12, len(z)).cumsum()
    target, counts = direct_ld(z, blocks, pos, 71)
    ld, support = family_ld_scores(z, blocks, pos, radius=71)
    np.testing.assert_array_equal(support, counts)
    np.testing.assert_allclose(ld, target, atol=2e-11, rtol=2e-11)

    splits = [0, 2, 13, 13, 51, 126, 143, 275, len(z)]
    tiles = ((pos[a:b], coo_matrix(z[a:b])) for a, b in zip(splits, splits[1:]))
    score, n = zip(*stream_family_ld(tiles, blocks, radius=71))
    np.testing.assert_allclose(score, ld, atol=5e-14)
    np.testing.assert_array_equal(n, counts)


def test_support_and_signed_scores_inclusive_radius():
    # The last two fully supported variants cancel the first one's self term
    # and contribute an additional -1. Each family has two typed members.
    z = np.array([[1, 1, -1, -1], [1, -1, -1, 1], [1, -1, -1, 1],
                  [1, 0, -1, 0], [0, 0, 0, 0], [1, 1, -1, -1]], float)
    blocks = [0, 1, 0, 1]
    pos = [0, 500000, 500000, 500000, 500000, 1000001]
    scores, support = family_ld_scores(z, blocks, pos)
    np.testing.assert_array_equal(support, [2, 2, 2, 1, 0, 2])
    np.testing.assert_allclose(scores, [-1, 1, 1, np.nan, np.nan, 1])
    scores, _ = family_ld_scores(z, blocks, pos, 0)
    np.testing.assert_allclose(scores, [1, 2, 2, np.nan, np.nan, 1])


def test_stream_yields_before_consuming_chromosome():
    def tiles():
        yield [1], [[1, 1]]
        yield [2], [[1, 1]]
        yield [3], [[1, 1]]
        raise AssertionError("Consumed a tile beyond the necessary window")
    ld, n = next(stream_family_ld(tiles(), [1, 2], radius=1))
    np.testing.assert_allclose(ld, 2.0)
    assert n == 2


def test_checks_and_empty_inputs():
    ld, n = family_ld_scores(np.empty((0, 2)), ["u", "v"], [])
    assert ld.size == n.size == 0
    with pytest.raises(ValueError, match="sorted"):
        list(stream_family_ld([([4], [[1]]), ([3], [[1]])], [1]))
    with pytest.raises(ValueError, match="coordinates"):
        family_ld_scores([[1]], [1], [np.nan])
    with pytest.raises(ValueError, match="nonnegative"):
        family_ld_scores([[1]], [1], [0], radius=-1)
    with pytest.raises(ValueError, match="positions and blocks"):
        family_ld_scores([[1]], [1, 2], [0])
    with pytest.raises(ValueError, match="finite"):
        family_ld_scores([[np.nan]], [1], [0])
