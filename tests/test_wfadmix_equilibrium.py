"""Exact gamete moments, inheritance, matching and repeated-population checks."""
import csv

import numpy as np
import pytest

from snipar.wfadmix.equilibrium import (DISTANCE, FIELDS, L, PER_CHROM, SCALE,
                                 _convergence, _forward, _genomes, _meiosis,
                                 _replicate, _segregation, _spouses, run)


def test_linked_gamete_kernel_and_diploid_units():
    rng = np.random.default_rng(53)
    g = rng.integers(0, 4, (20, 2, L), dtype=np.uint8)
    va, cu, ha, hu, ld, switches = _segregation(g)
    idx = np.arange(L)
    kernel = np.exp(-2 * DISTANCE * np.abs(np.subtract.outer(idx, idx)))
    kernel *= np.equal.outer(idx // PER_CHROM, idx // PER_CHROM)
    a, u = (g & 1).astype(float), (g >> 1).astype(float)
    da, du = a[:, 0] - a[:, 1], u[:, 0] - u[:, 1]
    np.testing.assert_allclose(va, ((da @ kernel) * da).sum(1) / (16 * L**2))
    np.testing.assert_allclose(cu, ((da @ kernel) * du).sum(1) / (8 * L * SCALE))
    for z, h in ((a, ha), (u, hu)):
        freq = z.mean((0, 1))
        assert h == pytest.approx((2 * freq * (1 - freq)).mean())
    left = idx[idx % PER_CHROM != PER_CHROM - 1]
    ac = a - a.mean((0, 1))
    assert ld == pytest.approx((ac[..., left] * ac[..., left+1]).mean())
    assert switches == (a[..., left] != a[..., left+1]).sum()


def test_recombination_preserves_joint_labels_and_exact_expected_scale():
    m = 12000
    genomes = np.zeros((2*m, 2, L), np.uint8)
    genomes[:m, 1] = 3  # Ancestry and allele in perfect coupling.
    genomes[m:] = 2
    starts = (genomes[:, :, ::PER_CHROM] & 1).flatten()
    children, t1, starts, offsets, breaks = _meiosis(
        genomes, np.arange(m), np.arange(m, 2*m), starts, np.zeros(len(starts)+1, np.int64), np.empty(0))
    x, u = _genomes(children)
    assert set(np.unique(children[:, 0])) == {0, 3}
    assert np.all(children[:, 1] == 2)
    np.testing.assert_allclose(x, t1)
    np.testing.assert_allclose(u, 2*L*t1 / SCALE)
    assert t1.mean() == pytest.approx(.25, abs=.003)
    var, cov, *_ = _segregation(genomes[:1])
    assert t1.var() == pytest.approx(var[0], rel=.04)
    assert np.cov(t1, u, ddof=0)[0, 1] == pytest.approx(cov[0], rel=.04)
    cross = children[:, 0, 1:] != children[:, 0, :-1]
    boundary = np.arange(1, L) % PER_CHROM == 0
    assert cross[:, boundary].mean() == pytest.approx(.5, abs=.01)
    assert cross[:, ~boundary].mean() == pytest.approx(-.5*np.expm1(-2*DISTANCE), abs=.003)
    # Every crossover switches ancestry in the first parental gamete. The
    # second parent is ancestry-homozygous. No chromosome-end extrapolation.
    assert len(breaks) / (len(starts)/2) == pytest.approx(1., abs=.018)
    assert len(breaks) > cross[:, ~boundary].sum()
    for step in range(2):
        for k, initial in enumerate(starts[:500]):
            points = breaks[offsets[k]:offsets[k+1]]
            assert np.all(np.diff(points) > 0) and np.all((points > 0) & (points < 1))
            state = initial ^ (np.searchsorted(points, (np.arange(PER_CHROM)+.5)*DISTANCE) % 2)
            np.testing.assert_array_equal(state, children.reshape(-1, PER_CHROM)[k] & 1)
        if step == 0:
            children, _, starts, offsets, breaks = _meiosis(
                children, np.arange(m), np.arange(m, 2*m), starts, offsets, breaks)


def test_joint_matching_no_sib_pairs_or_reused_adults():
    x, y = np.random.default_rng(791).normal(size=(2, 8000))
    a, b = _spouses(x, y, .9, .8)
    np.testing.assert_array_equal(np.sort(np.r_[a, b]), np.arange(len(x)))
    assert np.all(a//2 != b//2)
    for v in (x, y):
        assert np.corrcoef(v[a], v[b])[0, 1] > .25


def test_inherited_linkage_decay_and_paired_selection():
    data = _forward(1200, 20, 627, 0., 0., 2., 1.)
    path = data[0]
    ld = path[:, FIELDS.index("adjacent_ancestry_ld")]
    assert ld[0] > .24 and .10 < ld[-1] < .18
    assert path.shape[0] == 21
    assert path[-1, FIELDS.index("var_x")] == pytest.approx(data[1].var())
    assert path[-1, FIELDS.index("spouse_x")] == pytest.approx(np.corrcoef(data[4], data[5])[0, 1])
    assert path[0, FIELDS.index("mean_tract_cm")] == 100.
    assert 8 < path[-1, FIELDS.index("mean_tract_cm")] < 12
    assert path[-1, FIELDS.index("mean_tract_cm")] < path[-1, FIELDS.index("marker_tract_cm")]
    _, fits = _replicate(("both", 0, 912, 300, 20))
    before = dict(fits["both"])["pooled"]
    after = dict(fits["enrolled"])["pooled"]
    assert before[4:7] == after[4:7]  # Same pre-enrollment target and population slope.
    assert after[3] < before[3] and after[7] < 1 == before[7]


def test_convergence_detects_drift_and_late_change():
    paths = np.ones((20, 21, len(FIELDS)))
    tests = _convergence("both", paths, 5, 4.)
    assert all(c["passed"] for c in tests)
    paths[:, -5:, FIELDS.index("var_x")] *= .90
    paths[:, -1, FIELDS.index("heterozygosity_background")] = .95
    failed = {c["moment"] for c in _convergence("both", paths, 5, 4.) if not c["passed"]}
    assert failed == {"var_x", "heterozygosity_background"}


def test_reproducibility_across_workers_and_null(tmp_path):
    for w in (1, 2):
        run(tmp_path/str(w), families=100, generations=12, window=4, reps=4,
            workers=w, scenarios=["both", "null"])
    for name in ("summary.tsv", "trajectories.tsv", "convergence.tsv"):
        assert (tmp_path/"1"/name).read_bytes() == (tmp_path/"2"/name).read_bytes()
    with (tmp_path/"1"/"summary.tsv").open() as f:
        data = list(csv.DictReader(f, delimiter="\t"))
    assert len(data) == 18
    assert all(float(r["transmission_target"]) == 0. for r in data if r["scenario"] == "null")
    with pytest.raises(ValueError, match="even"):
        run(tmp_path/"invalid", families=101)
    with pytest.raises(ValueError, match="20"):
        run(tmp_path/"over_limit", generations=21)
