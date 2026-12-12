"""Working information diagnostics conditional on a shared pilot."""
import numpy as np
import pytest
from snipar.rdr_power.information import describe, partition
from snipar.rdr_power.quadratic import weighting


def test_increment_with_independent_blocks_and_a_duplicate():
    labels = ["within", "rdr_fisher", "sib_duo", "sib_trio", "contrast_reml", "duo_trio"]
    s = np.diag([0.2, 1.0, 0.25, 1 / 3, 0.5, 0.25])
    s[5, 2] = s[2, 5] = 0.25
    p = partition(s, labels, [0, 1], range(6))
    assert p["existing_precision"] == pytest.approx(6.0)
    assert p["relative_information"] == pytest.approx(15 / 6)
    assert p["groups"]["one_parent_between"]["added_precision"] == pytest.approx(4.0)
    assert p["groups"]["other_between"]["added_precision"] == pytest.approx(3.0)
    assert p["groups"]["sibling_contrast"]["added_precision"] == pytest.approx(2.0)


def test_shared_pilot_and_denominator():
    rng = np.random.default_rng(337)
    a = rng.normal(size=(5, 8))
    traces = a @ a.T
    names = ["within", "sib_duo", "trio_trio", "contrast_reml"]
    p = describe(traces, 0.43, names, [0], range(4))
    assert p["available"]
    w = weighting(np.stack([traces] * 3), 0.0, 0.43, [0, 1, 2, 3])
    u = np.r_[w, -0.43]
    assert p["joint12_precision"] == pytest.approx(0.5 / (u @ traces @ u))
    assert 1 + sum(z["increment_over_existing"] for z in p["groups"].values()) == pytest.approx(
        p["relative_information"]
    )
    assert all(z["increment_over_existing"] >= 0 for z in p["groups"].values())
    perm = [3, 0, 1, 2, 4]
    q = describe(traces[np.ix_(perm, perm)], 0.43, [names[i] for i in perm[:-1]], [1], range(4))
    for k in p["groups"]:
        assert p["groups"][k]["added_precision"] == pytest.approx(q["groups"][k]["added_precision"])


def test_degenerate_and_sibling_only_designs():
    z = describe(np.zeros((3, 3)), 0.2, ["within", "contrast_reml"], [0], [0, 1])
    assert not z["available"]
    p = partition(np.eye(3), ["within", "sib_sib", "contrast_reml"], [0], [0, 1, 2])
    assert set(p["groups"]) == {"other_between", "sibling_contrast"}
    assert p["relative_information"] == 3.0
