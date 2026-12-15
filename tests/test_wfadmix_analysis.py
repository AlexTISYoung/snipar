import csv
import json
from itertools import product

import numpy as np
import pytest
from scipy.special import expit

from experiments.benchmark import power
from experiments.simulate import Scenario, replicate, segregation
from experiments.workbench_demo import generate
from snipar.scripts.pgs import cli
from snipar.wfadmix.estimate import block, designs, fit_file, pedigree, solve
from snipar.wfadmix.exact import exact_scores, compare
from snipar.wfadmix.origin import anchors, posterior, score
from snipar.wfadmix.workbench import prepare


def test_multisource_partialling_and_sandwich():
    rng = np.random.default_rng(9)
    g = np.repeat(np.arange(50), 3)
    raw = rng.dirichlet([1, 1, 1], len(g))[:, :2]
    y = raw @ [2, -4] + rng.normal(size=len(g))*.15 + np.repeat(rng.normal(size=50), 3)
    result = solve([block(raw, y, g, np.empty((len(g), 0)), sibling=True)])
    full = np.column_stack([raw, np.eye(50)[g]])
    b = np.linalg.lstsq(full, y, rcond=None)[0]
    resid = y-full@b
    meat = (full * resid[:, None]).reshape(50, 3, -1).sum(axis=1)
    u = meat @ np.linalg.inv(full.T @ full)
    np.testing.assert_allclose(result["beta"], b[:2])
    np.testing.assert_allclose(result["covariance"], (u.T@u)[:2, :2]*50/49)


def test_duo_transmission_and_family_fallback():
    rng = np.random.default_rng(44)
    g = np.repeat(np.arange(40), 2)
    p = rng.uniform(.3, .7, (40, 1))[g]
    t = p/2 + rng.uniform(-.1, .1, p.shape)
    x = t + .25
    y = 10*x[:, 0] + 16*p[:, 0]
    t[0] = np.nan
    na = np.full_like(p, np.nan)
    d = designs(y, g, x, p, na, t)
    assert solve(d["duos"])["families"] == 39
    assert solve(d["pooled"])["families"] == 40
    for key in ["duos", "pooled", "sibling_differences"]:
        assert solve(d[key])["beta"][0] == pytest.approx(10.)


def test_rank_failure_and_empty():
    assert solve([])["status"] != "ok"
    g = np.arange(10)
    one = np.ones((10, 1))
    assert solve([block(one, g, g, one)])["status"] == "rank deficient contrasts"
    rows = [dict(family=f, child=f, parent1="dad", parent2="") for f in ("a", "b")]
    with pytest.raises(ValueError, match="shared"):
        pedigree(rows)


def test_hmm_matches_enumeration():
    obs = np.array([1, 0, 0, -1, -1])[:, None]
    cm = np.array([0., 4., 6., 18., 33.])
    state = np.array(list(product((1, -1), repeat=len(obs))))
    prob = -.5*np.expm1(-2*.15*np.diff(cm)/100)
    emission = np.where(obs.T == 0, 1., np.where(state == obs.T, .99, .01))
    trans = np.where(np.diff(state, axis=1) == 0, 1-prob, prob)
    joint = emission.prod(axis=1)*trans.prod(axis=1)
    expected = joint@(state == 1)/joint.sum()
    np.testing.assert_allclose(posterior(obs, cm, .15, .01)[:, 0], expected)
    np.testing.assert_allclose(posterior(obs*0, cm), .5)
    np.testing.assert_allclose(posterior(obs, cm, 0), expit(-np.log(999)))
    c = np.array([[0, 1], [0, 1], [1, 1]])
    p = np.array([[0, 0], [0, 1], [0, 0]])
    a, err = anchors(c, p)
    assert a.tolist() == [1, 0, 0] and err.tolist() == [False, False, True]


def test_complete_recovery_requires_both_physical_copies_everywhere():
    z = np.array([[[0, 1], [0, 0]], [[1, 1], [0, 1]], [[0, 0], [1, 1]]])
    h = z.copy()
    h[:, 1, :] = 0  # second parent has indistinguishable ancestry on both copies
    x, mid = exact_scores(h, z, [1, 3])
    np.testing.assert_allclose(mid, [.75, .25])
    np.testing.assert_allclose(x[:, 1], [.375, .5, 0])
    z2 = z.copy()
    z2[:, 1, 1] = 0
    assert exact_scores(h, z2, [1, 3]) is None
    assert exact_scores(h, z2, [1, 0]) is not None
    assert exact_scores(h[:2], z[:2], [1, 1]) is None
    bad = h.copy()
    bad[0, 0, 0] = 1
    with pytest.raises(ValueError, match="Disagreement"):
        exact_scores(bad, z, [1, 3])
    families = [(h, z, [1, 3], x[:, 0]*2+i) for i in range(12)]
    assert compare(families, 2)["siblings"]["beta"][0] == pytest.approx(2.)


def test_power_and_simulation_targets():
    assert power()["se"] == pytest.approx(.226786, abs=1e-6)
    assert power()["power"] == pytest.approx(.596693, abs=1e-6)
    a = np.zeros((1, 2, 2, 2))
    a[:, :, 1] = 1
    np.testing.assert_allclose(segregation(a, a, 2, 2), 1/32)
    fits, checks = replicate(Scenario(), 100, np.random.default_rng(3))
    assert checks["sampled_tag_contrast"] == 2
    for f in fits:
        if f["score"] == "LAI":
            assert f["numerator"]/f["denominator"] == pytest.approx(2.)


def test_end_to_end(tmp_path):
    p = tmp_path/"prepared"
    generate(tmp_path)
    prepare(tmp_path, p)
    args = [p/"families.tsv", p/"phased.vcf", tmp_path/"truth.tsv", p/"map.tsv"]
    data = score(*args, ["A", "B"], tmp_path/"scores")
    assert data["counts"]["unresolved"] == 0
    assert data["counts"]["unknown_parent1_roles"] == 8
    path = tmp_path/"scores/scores.tsv"
    cli(["--transmission", "fit", "--scores", str(path), "--axes", "A", "--baseline", "B",
          "--out", str(tmp_path/"fit.json")])
    m = json.loads((tmp_path/"fit.json").read_text())["models"]
    assert m["pooled"]["beta"][0] == pytest.approx(9.462748)
    assert m["duos"]["families"] == m["trios"]["families"] == m["sibs_only"]["families"] == 16
    with pytest.raises(ValueError, match="baseline"):
        fit_file(path, ["A", "B"], "B")
    with path.open() as source:
        rows = list(csv.DictReader(source, delimiter="\t"))
    rows[2]["p1_A"], rows[2]["p1_B"] = ".5", ".5"
    with path.open("w") as dest:
        writer = csv.DictWriter(dest, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    with pytest.raises(ValueError, match="unobserved"):
        fit_file(path, ["A"], "B")
    args[3].write_text(args[3].read_text().replace("1000000\t0", "99999\t0", 1))
    with pytest.raises(ValueError, match="coordinates"):
        score(*args, ["A", "B"], tmp_path/"bad")
