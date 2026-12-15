import json
from pathlib import Path

import numpy as np
import pytest

from snipar.wfadmix.pc import calibration, loading_weights, main, parent_model, project, table


def fixture(tmp_path):
    # Both markers use M*2p(1-p)=1. Marker 2 scores the reference allele.
    (tmp_path / "load").write_text("chrom\tpos\tref\talt\ta1\tp\tPC1\n"
                                   "1\t1\tA\tG\tG\t0.5\t2\n"
                                   "1\t2\tC\tT\tC\t0.5\t1\n")
    (tmp_path / "vcf").write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\td\tm\ta\tb\n"
                                  "1\t1\trs1\tA\tG\t.\tPASS\t.\tGT\t1|1\t0|0\t0|1\t1|0\n"
                                  "1\t2\trs2\tC\tT\t.\tPASS\t.\tGT\t0|1\t1|1\t0|1\t1|1\n")
    (tmp_path / "fam").write_text("family\tchild\tparent1\tparent2\trole1\trole2\ty\n"
                                  "f\ta\td\tm\tfather\tmother\t100\n"
                                  "f\tb\td\tm\tfather\tmother\t200\n")
    (tmp_path / "ori").write_text("chrom\tpos\tchild\tparent1\thap\n"
                                  "1\t1\ta\td\t2\n1\t1\tb\td\t1\n"
                                  "1\t2\ta\td\t1\n1\t2\tb\td\t0\n")
    return [tmp_path / x for x in ("vcf", "fam", "ori", "load")] + ["PC1", tmp_path / "out"]


def test_allele_and_scale(tmp_path):
    args = fixture(tmp_path)
    rows, audit = project(*args)
    assert audit["matched"] == 2
    assert [r["t1_PC1"] for r in rows] == [1.5, .5]
    assert [r["p1_PC1"] for r in rows] == [2., 2.]
    assert [r["x_PC1"] for r in rows] == [0., -1.]
    assert all(r["t1_PC1"]+r["t2_PC1"] == r["x_PC1"] for r in rows)
    assert audit["snipar_center_shift"] == -.5
    released = tmp_path / "released.tsv"
    released.write_text("id\tPC1\nd\t2\nm\t-3\n")
    assert calibration(rows, "PC1", released)["parent_vs_release"]["rmse"] == 0
    assert (args[-1] / "weights.txt").read_text().splitlines()[-1] == "rs2 1.0 C T"


def test_missing_orientation_excludes_site_for_entire_family(tmp_path):
    args = fixture(tmp_path)
    args[2].write_text(args[2].read_text().replace("1\t2\ta\td\t1", "1\t2\ta\td\t0"))
    rows, audit = project(*args)
    assert audit["retained"] == 0
    assert all(r["x_PC1"] == "" for r in rows)
    rows, _ = project(*args, min_coverage=.5)
    assert all(r["x_PC1"] == 0 and r["t1_PC1"] == 1 for r in rows)
    assert next(table(args[-1] / "coverage.tsv"))["n_used"] == "1"


def test_remove_mismatch_and_no_unknown_parent_roles_in_snipar(tmp_path):
    args = fixture(tmp_path)
    args[0].write_text(args[0].read_text().replace("rs2\tC\tT", "rs2\tT\tC"))
    args[1].write_text(args[1].read_text().replace("father", "unknown"))
    rows, audit = project(*args, min_coverage=.5)
    assert audit["variant_status"]["allele_mismatch"] == 1
    assert audit["snipar_eligible"] == 0
    assert rows[0]["t1_PC1"] == 1


def test_bad_orientation_and_loading_rejected(tmp_path):
    args = fixture(tmp_path)
    args[2].write_text(args[2].read_text().replace("a\td", "a\tm"))
    with pytest.raises(ValueError, match="orientation"):
        project(*args)
    args[3].write_text(args[3].read_text().replace("0.5", "0"))
    with pytest.raises(ValueError, match="loading"):
        loading_weights(args[3], "PC1")


def test_parent_outcome_distinct_from_child(tmp_path):
    phen = tmp_path / "y"
    parents = np.arange(10, dtype=float)
    transmitted = np.sin(parents)
    rows = [dict(family=str(i), child=str(i)+"a", parent1=str(i), parent2="",
                 p1_PC1=f, t1_PC1=t, y=0) for i, (f, t) in enumerate(zip(parents, transmitted))]
    phen.write_text("parent\ty\n" + "".join(f"{i}\t{z}\n" for i, z in
                                          enumerate(1+3*parents-2*transmitted)))
    model = parent_model(rows + [dict(rows[0], child="0b")], phen, "PC1")
    assert model["parents"] == 10 and model["pairs"] == 11
    np.testing.assert_allclose(model["beta"], [-2*np.std(parents), 3*np.std(parents), 1])


def test_synthetic_pc_projection(tmp_path):
    examples = Path(__file__).resolve().parents[1] / "examples/wfadmix/examples"
    work = examples / "workbench"
    main(["--vcf", str(work / "prepared/phased.vcf"), "--families", str(work / "prepared/families.tsv"),
          "--loadings", str(examples / "pc/loadings.tsv"), "--orientation", str(work / "truth_origins.tsv"),
          "--parent-phenotypes", str(examples / "pc/parent_phenotypes.tsv"), "--out", str(tmp_path)])
    result = json.loads((tmp_path / "pc.json").read_text())
    assert result["audit"]["matched"] == 200
    assert result["child_fit"]["models"]["pooled"]["status"] == "ok"
    assert result["calibration"]["max_trio_sum_error"] < 1e-12
    assert result["parent_fit"]["status"] == "ok"


def test_projected_pc_matches_native_pgs_with_shared_map(tmp_path):
    pytest.importorskip("snipar.imputation.impute_from_sibs")
    examples = Path(__file__).resolve().parents[1] / "examples/wfadmix/examples"
    work = examples / "workbench"
    main(["--vcf", str(work / "prepared/phased.vcf"), "--families", str(work / "prepared/families.tsv"),
          "--loadings", str(examples / "pc/loadings.tsv"), "--map", str(work / "prepared/map.tsv"),
          "--out", str(tmp_path)])
    from experiments.compare_pgs import compare
    before = (tmp_path / "pc.json").read_bytes()
    compare(tmp_path, work / "prepared/phased.vcf", examples / "pc/map_@.txt", tmp_path / "check")
    assert (tmp_path / "pc.json").read_bytes() == before
    result = json.loads((tmp_path / "check/comparison.json").read_text())["snipar"]
    for group in ("child", "parent", "transmitted"):
        assert result[group]["n"] > 0
        assert result[group]["max_abs"] < 1e-10


def test_map_only_orientation(tmp_path):
    from snipar.wfadmix.pc import genotype_orientation
    args = fixture(tmp_path)
    # Remove the deliberate phase switch in child a for this two-site HMM.
    args[0].write_text(args[0].read_text().replace("1|1\t0|1\t1|1\n", "1|1\t1|0\t1|1\n"))
    genetic = tmp_path / "map.tsv"
    genetic.write_text("chrom\tpos\tcm\n1\t1\t0\n1\t2\t1\n")
    stats = genotype_orientation(args[0], args[1], genetic, args[2], .9)
    assert stats["unresolved"] == 0
    rows, _ = project(*args)
    assert [r["t1_PC1"] for r in rows] == [1.5, .5]
