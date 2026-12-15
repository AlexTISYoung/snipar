"""Native robust PGS axes, marker coverage and registration against GRDR families."""
import csv
import gzip
import json

import numpy as np
import pytest

from snipar.rdr_ancestry_input import read_scores
from snipar.scripts.rdr import main
from test_rdr_pooled_stream import design_at


_IDS = "FID IID FATHER_ID MOTHER_ID".split()
_SCORES = "proband sibship paternal maternal paternal_haplotype maternal_haplotype".split()
_QC = "shared_n shared_total shared_mass shared_metric".split()
_SHARED = ["shared_"+key for key in _SCORES if key != "sibship"]


def _write(path, rows, fields=None):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "wt") as f:
        writer = csv.DictWriter(f, fieldnames=fields or _IDS + _QC + _SHARED + _SCORES,
                                delimiter=" ", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


def _row(iid, **changes):
    # The ordinary score deliberately uses a different mask. GRDR must use
    # shared_* values, and choose the maternal transmission for this duo.
    row = dict(FID="0", IID=iid, FATHER_ID="NA", MOTHER_ID="mom",
               shared_n=98, shared_total=100, shared_mass=.99, shared_metric="weight",
               shared_proband=.5, shared_paternal="NA", shared_maternal=-.2,
               shared_paternal_haplotype=.3, shared_maternal_haplotype=.2,
               proband=12, sibship="NA", paternal="NA", maternal=10,
               paternal_haplotype=4, maternal_haplotype=8)
    row.update(changes)
    return row


def test_shared_scores_by_iid_and_parent(tmp_path):
    a = _write(tmp_path/"PC1.pgs.txt", [_row("01"), _row("02", shared_proband=-2)])
    b = _write(tmp_path/"PC2.pgs.txt.gz", [
        _row("02", shared_proband=3), _row("01", shared_maternal_haplotype=-.1),
        _row("not_measured", shared_mass=0)])
    scores = read_scores([a,b], ["01","02"], [2,2], pcs=True)
    assert scores["axes"] == ["PC1", "PC2"]
    np.testing.assert_allclose(scores["x"], [[.5,.5], [-2,3]])
    np.testing.assert_allclose(scores["t1"]-scores["p1"]/2, [[.3,0],[.3,.3]])
    assert np.isnan(scores["p2"]).all()
    assert scores["pc_coverage"]["PC1"]["min_fraction"] == .98
    fields = _IDS + _QC + _SHARED[:3] + _SCORES[:4]
    u = _write(tmp_path/"U.pgs.txt", [_row("01")], fields)
    assert np.isnan(read_scores(u, ["01"], [1], pcs=True)["t1"]).all()


def test_legacy_scores_require_coverage_warning(tmp_path):
    path = _write(tmp_path/"PC1.pgs.txt", [_row("a")], _IDS+_SCORES)
    with pytest.warns(UserWarning, match="Coverage cannot be verified"):
        scores = read_scores(path, ["a"], [1], pcs=True)
    assert not scores["pc_coverage"]["PC1"]["verified"]
    with pytest.raises(ValueError, match="requires verified shared markers"):
        read_scores(path, ["a"], [1], pcs=True, min_pc_coverage=.99)
    assert scores["x"][0,0] == 12 and scores["t1"][0,0] == 8


@pytest.mark.parametrize("change", [{"shared_n":97}, {"shared_mass":.97}])
def test_coverage_gates_every_axis_without_changing_roster(tmp_path, change):
    a = _write(tmp_path/"A.pgs.txt", [_row("1")])
    b = _write(tmp_path/"B.pgs.txt", [_row("1", **change)])
    with pytest.raises(ValueError, match="B: shared marker coverage below"):
        read_scores([a,b], ["1"], [2], pcs=True)
    assert read_scores([a,b], ["1"], [2], pcs=True, min_pc_coverage=.96)["x"].shape == (1,2)


@pytest.mark.parametrize("change, error", [
    (dict(shared_mass=float("nan")), "invalid"),
    (dict(shared_mass=1.2), "invalid"),
    (dict(shared_n=-1), "invalid"),
    (dict(shared_total=0), "invalid"),
    (dict(shared_metric="other"), "invalid"),
    (dict(shared_proband="NA"), "missing proband"),
    (dict(shared_maternal=float("inf")), "Nonfinite"),
    (dict(shared_paternal=.5), "without a parent ID"),
    (dict(FATHER_ID="mom"), "Invalid parent IDs"),
    (dict(MOTHER_ID="1"), "Invalid parent IDs"),
    (dict(MOTHER_ID="other"), "parent IDs"),
    (dict(FID="other"), "family"),
])
def test_invalid_metadata_and_pedigree(tmp_path, change, error):
    a = _write(tmp_path/"A.pgs.txt", [_row("1")])
    b = _write(tmp_path/"B.pgs.txt", [_row("1", **change)])
    with pytest.raises(ValueError, match=error):
        read_scores([a,b], ["1"], [1], pcs=True)


def test_coverage_matches_within_nuclear_family(tmp_path):
    path = _write(tmp_path/"A.pgs.txt", [_row("1"), _row("2", shared_n=99)])
    with pytest.raises(ValueError, match="within a sibship"):
        read_scores(path, ["1","2"], [1,1], pcs=True)


def test_mixed_duplicate_or_incomplete_tables(tmp_path):
    a = _write(tmp_path/"A.pgs.txt", [_row("1")])
    b = tmp_path/"B.pgs.txt"
    b.write_text("IID PC2\n1 1\n")
    with pytest.raises(ValueError, match="mixing"):
        read_scores([a,b], ["1"], [1], pcs=True)
    with pytest.raises(ValueError, match="prefix"):
        read_scores([a,a], ["1"], [1], pcs=True)
    with pytest.raises(ValueError, match="missing 1"):
        read_scores(a, ["1","2"], [1,1], pcs=True)
    with pytest.raises(ValueError, match="duplicate PGS"):
        read_scores(_write(b, [_row("1")]*2), ["1"], [1], pcs=True)
    with pytest.raises(ValueError, match="incomplete shared"):
        read_scores(_write(b, [_row("1")], _IDS+_QC+_SCORES), ["1"], [1], pcs=True)
    with pytest.raises(ValueError, match="both transmitted"):
        read_scores(_write(b, [_row("1")], _IDS+_SCORES[:-1]), ["1"], [1], pcs=True)
    with pytest.raises(ValueError, match="--pc-scores"):
        read_scores(a, ["1"], [1])


def test_joint12_with_two_pgs_matches_transmission_table(tmp_path):
    design = design_at(tmp_path)
    with design.pedigree.open() as f:
        ped = list(csv.DictReader(f, delimiter="\t"))
    typed = set((tmp_path/"gen").read_text().splitlines()[1:])
    rng = np.random.default_rng(7165)
    axes = ["PC1", "PC2"]
    files = [tmp_path/(axis+".pgs.txt") for axis in axes]
    # Several distinct full sibships share the same pedigree FID. The PGS
    # files omit the IDs of untyped parents, including those of sibling pairs.
    values = {i: rng.normal(size=2) for i in sorted(typed)}
    native = [[], []]
    reference = tmp_path/"reference.tsv"
    with reference.open("w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["family","child","parent1","parent2"]+
                   [k+"_"+j for k in ("x","p1","p2","t1") for j in axes])
        for r in ped:
            c = r["child_id"]
            p, m = (r[k] if r[k] in typed else "NA" for k in ("father_id","mother_id"))
            x, father, mother = (values.get(i, ["NA"]*2) for i in (c,p,m))
            tp, tm = rng.normal(size=2), rng.normal(size=2)
            for j, rows in enumerate(native):
                shared = [x[j],father[j],mother[j],tp[j],tm[j]]
                rows.append(_row(c, FID=r["block_id"], FATHER_ID=p, MOTHER_ID=m,
                                 shared_metric="loading", **dict(zip(_SHARED, shared))))
            if p == "NA":
                p, m, father, mother, tp = m, p, mother, father, tm
            w.writerow([r["family_id"],c,p,m,*x,*father,*mother,*(tp if p!="NA" else ["NA"]*2)])
    for path, rows in zip(files,native):
        rng.shuffle(rows)
        _write(path,rows)

    def fit(*options):
        main(["joint12","--design",str(design.out),"--phenotypes",str(tmp_path/"ph"),
              "--covariates","age","--out",str(tmp_path/"fit"),*map(str,options)])
        return json.loads((tmp_path/"fit.qc.json").read_text())["ancestry"]

    expected = fit("--pc-scores",reference)
    result = fit("--pc-scores",*files,"--ancestry-pedigree",design.pedigree)
    assert result["format"] == "pgs" and result["axes"] == axes
    # This fixture also makes child c0f00 a typed parent of two offspring.
    assert result["children"] == expected["children"] == dict(
        trio=36, duo=56, siblings=70, unused_for_slope=0)
    assert all(v["verified"] and v["metric"]=="loading" for v in result["pc_coverage"].values())
    for key in ("slope","slope_covariance","adjusted","change","paired_covariance"):
        np.testing.assert_allclose(result[key], expected[key], atol=1e-10)
    with pytest.raises(SystemExit):
        fit("--pc-scores",*files,"--min-pc-coverage",1)
    with pytest.raises(SystemExit):
        fit("--min-pc-coverage",.9)
    with pytest.raises(SystemExit):
        fit("--pc-scores",reference,"--min-pc-coverage",.95)
    # Same pair of parent IDs with reversed roles must fail even without
    # explicitly supplying the pedigree, using parent IDs in the GRDR cache.
    row = next(r for r in native[0] if r["FATHER_ID"]!="NA" and r["MOTHER_ID"]!="NA")
    row["FATHER_ID"],row["MOTHER_ID"] = row["MOTHER_ID"],row["FATHER_ID"]
    _write(files[0],native[0])
    with pytest.raises(SystemExit):
        fit("--pc-scores",*files)
