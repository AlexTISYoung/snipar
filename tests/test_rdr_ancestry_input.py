"""The ancestry reader uses the genetic roster, not row order or embedded y."""

import csv
import gzip

import numpy as np
import pytest

from snipar.rdr_ancestry_input import read_scores


def test_wfadmix_score_roundtrip(tmp_path):
    from snipar.wfadmix import estimate
    from snipar.scripts.pgs import cli
    from snipar.wfadmix.workbench import prepare
    from experiments.workbench_demo import generate
    p = tmp_path/"prepared"
    generate(tmp_path)
    prepare(tmp_path, p)
    cli(["--transmission", "score", "--families", str(p/"families.tsv"),
         "--vcf", str(p/"phased.vcf"), "--calls", str(tmp_path/"truth.tsv"),
         "--map", str(p/"map.tsv"), "--sources", "A", "B", "--out", str(tmp_path/"scores")])
    path = tmp_path/"scores/scores.tsv"
    with path.open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))[::-1]
    data = read_scores(path,[r["child"] for r in rows],[r["family"] for r in rows])
    _,y,home,x,p1,p2,t1,cov = estimate.load_scores(rows, ["A"], "B")
    for key,value in zip(("x","p1","p2","t1"),(x,p1,p2,t1)):
        np.testing.assert_allclose(data[key],value,equal_nan=True)
    for m in estimate.design_masks(y,home,x,p1,p2,t1,cov)[:3]:
        assert len(np.unique(home[m]))==16


@pytest.fixture
def ped(tmp_path):
    path = tmp_path / "ped.tsv"
    path.write_text("family_id child_id father_id mother_id block_id\n"
                    "siblings s1 a b 9\nsiblings s2 a b 9\n"
                    "duo d absent mom 9\ntrio c dad mum 7\n")
    return path


@pytest.fixture
def global_scores(tmp_path):
    path = tmp_path / "global.tsv"
    path.write_text("#FID IID A B C\n"
                    "9 s2 0.25 .35 .40\n9 d 0 .4 .6\n9 mom 0 .6 .4\n"
                    "9 s1 0.15 .25 .6\n7 c .30 .50 .20\n"
                    "7 mum .20 .70 .10\n7 dad .5 .1 .4\n")
    return path


def test_global_scores(global_scores, ped):
    ids = ["c", "s2", "s1", "d"]
    home = [1, 9, 9, 4]
    plain = read_scores(global_scores, ids, home)
    assert plain["axes"] == ["A", "B"]
    assert plain["baseline"] == "C"
    assert plain["format"] == "iid"
    assert np.isnan(plain["p1"]).all()
    assert np.isnan(plain["t1"]).all()
    result = read_scores(global_scores, ids, home, baseline="B", pedigree=ped)
    assert result["axes"] == ["A", "C"]
    np.testing.assert_allclose(result["x"], [[.30,.20],[.25,.40],[.15,.60],[0,.6]])
    np.testing.assert_allclose(result["p1"][0], [.5,.4])
    np.testing.assert_allclose(result["p2"][0], [.2,.1])
    assert np.isnan(result["p1"][1:]).all()
    assert np.isnan(result["p2"][1:3]).all()
    assert np.isnan(result["t1"]).all()  # Even with a scored mother for d.
    # Changing the omitted source leaves the column space with an intercept unchanged.
    original = np.column_stack([plain["x"], np.ones(4)])
    rebased = np.column_stack([result["x"], np.ones(4)])
    np.testing.assert_allclose(original @ np.linalg.pinv(original),
                               rebased @ np.linalg.pinv(rebased), atol=1e-12)


def _native(tmp_path, **changes):
    path = tmp_path / "scores.tsv.gz"
    columns = ["family", "child", "parent1", "parent2", "role1", "role2", "y"]
    names = ["x", "p1", "p2", "t1"]
    columns += [k + "_" + v for k in names for v in ("A", "B")]
    columns += [k + "_coverage" for k in names]
    with gzip.open(path, "wt", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerow(dict(family="other", child="c", parent1="dad", parent2="mum",
                             x_A=.4, x_B=.6, p1_A=.5, p1_B=.5, p2_A=.2, p2_B=.8))
        row = dict(family="one", child="d", parent1="mom", role1="mother", y="ignored",
                   x_A=.4, x_B=.6, p1_A=.2, p1_B=.8, t1_A=.15, t1_B=.35,
                   x_coverage=1, p1_coverage=.97, t1_coverage=.97)
        row.update(changes)
        writer.writerow(row)
        for child in ("s1", "s2"):
            writer.writerow(dict(family="second", child=child, x_A=1, x_B=0))
    return path


def test_wfadmix(tmp_path, ped):
    result = read_scores(_native(tmp_path), ["s2","d","c","s1"], [2,3,1,2], pedigree=ped)
    assert result["format"] == "wfadmix"
    assert result["axes"] == ["A"] and result["baseline"] == "B"
    np.testing.assert_allclose(result["x"][:, 0], [1,.4,.4,1])
    np.testing.assert_allclose(result["t1"][:, 0], [np.nan,.15,np.nan,np.nan])
    np.testing.assert_allclose(result["p1"][:, 0], [np.nan,.2,.5,np.nan])
    np.testing.assert_allclose(result["p2"][:, 0], [np.nan,np.nan,.2,np.nan])
    assert (result["t1"][1,0] - .5*result["p1"][1,0]) == pytest.approx(.05)


def test_failed_trio_is_not_duo(tmp_path):
    result = read_scores(_native(tmp_path, parent2="other"), ["d"], [9])
    assert np.isnan(result["t1"]).all()
    assert np.isnan(result["p2"]).all()


@pytest.mark.parametrize("changes, message", [
    (dict(parent1="dad"), "disagrees"),
    (dict(role1="father"), "disagrees"),
    (dict(parent1=""), "unobserved"),
    (dict(t1_A=.3, t1_B=.7), "0.5"),
    (dict(t1_B=""), "Incomplete"),
    (dict(t1_coverage=.96), "matching coverage"),
    (dict(child="c"), "Duplicate"),
    (dict(family="other"), "full-sibship"),
])
def test_invalid_wfadmix(tmp_path, ped, changes, message):
    with pytest.raises(ValueError, match=message):
        read_scores(_native(tmp_path, **changes), ["c","d"], [1,2], pedigree=ped)


@pytest.mark.parametrize("table, message", [
    ("IID A A\na .2 .8", "duplicate columns"),
    ("IID A B\na .2 .8\na .2 .8", "Duplicate"),
    ("IID A B\nb .2 .8", "Missing child"),
    ("IID A B\na NA NA", "Missing child"),
    ("IID A B\na NA .4", "Incomplete"),
    ("IID A B\na nan .4", "finite"),
    ("IID A B\na 1.1 -.1", "nonnegative"),
    ("IID A B\na .3 .4", "summing"),
    ("IID A B\na .2", "number of fields"),
    ("IID A\na 1", "two named"),
    ("family child parent1 parent2 x_A x_B\nb a NA NA .2 .8", "axes must agree"),
])
def test_invalid_input(tmp_path, table, message):
    path = tmp_path / "scores.tsv"
    path.write_text(table + "\n")
    with pytest.raises(ValueError, match=message):
        read_scores(path, ["a"], [1])


def test_misalignment(global_scores, ped):
    with pytest.raises(ValueError, match="full-sibship"):
        read_scores(global_scores, ["s1","s2"], [1,2], pedigree=ped)
    with pytest.raises(ValueError, match="unique"):
        read_scores(global_scores, ["s1","s1"], [1,1])
    with pytest.raises(ValueError, match="baseline"):
        read_scores(global_scores, ["s1"], [1], baseline="missing")


def test_projected_pc(tmp_path):
    path = tmp_path / "pc.tsv"
    path.write_text("family\tchild\tparent1\tparent2\tx_PC1\tp1_PC1\tp2_PC1\tt1_PC1\tt2_PC1\n"
                    "a\t0001\tp\t\t-2.2\t-.7\t\t-1.1\t\n")
    r = read_scores(path, ["0001"], [4], pcs=True)
    assert r["axes"] == ["PC1"] and r["baseline"] is None
    assert r["t1"][0,0] == -1.1
    assert r["x"][0,0] == -2.2
    with pytest.raises(ValueError, match="baseline"):
        read_scores(path, ["0001"], [4], pcs=True, baseline="PC1")
