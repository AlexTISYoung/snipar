import csv
import json
from pathlib import Path

import numpy as np
import pytest

from experiments.pc_reference import calibration, loading_weights, parent_model, project
from snipar.wfadmix.estimate import fit_file
from snipar.wfadmix.phase import genotype_orientation, table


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
    rows, audit = project(work / "prepared/phased.vcf", work / "prepared/families.tsv",
                          work / "truth_origins.tsv", examples / "pc/loadings.tsv", "PC1", tmp_path)
    assert audit["matched"] == 200
    assert fit_file(rows, ["PC1"])["models"]["pooled"]["status"] == "ok"
    assert calibration(rows, "PC1")["max_trio_sum_error"] < 1e-12
    assert parent_model(rows, examples / "pc/parent_phenotypes.tsv", "PC1")["status"] == "ok"


def test_robust_pgs_matches_independent_transmissions_on_both_axes(tmp_path):
    pytest.importorskip("snipar.imputation.impute_from_sibs")
    from experiments.compare_pgs import compare

    compare(tmp_path)
    result = json.loads((tmp_path / "comparison.json").read_text())
    for pc in ("PC1", "PC3"):
        assert (tmp_path / f"axes.{pc}.pgs.txt").stat().st_size > 0
        for group, n in [("child", 88), ("parent", 60), ("transmitted", 60)]:
            assert result[pc][group]["n"] == n
            assert result[pc][group]["max_abs"] < 1e-10


def test_native_pgs_common_family_mask_matches_direct_projection_with_missing_calls(tmp_path):
    pytest.importorskip("snipar.imputation.impute_from_sibs")
    from experiments.compare_pgs import compare
    from snipar.rdr_ancestry_input import read_scores

    # Missing a sibling's genotype, a mother in a trio family, and a child in a
    # two-offspring maternal duo family. Two chromosomes exercise accumulation.
    source = Path(__file__).resolve().parents[1] / "examples/wfadmix/examples/workbench/prepared/phased.vcf"
    missing = {("1", "1000000"): "F003_C2", ("1", "2000000"): "F004_P1", ("2", "1000000"): "F008_C1"}
    vcf = tmp_path / "masked.vcf"
    with source.open() as data, vcf.open("w") as target:
        for line in data:
            if line.startswith("#CHROM"):
                header = line.rstrip().split("\t")
            fields = line.rstrip().split("\t")
            sample = missing.get(tuple(fields[:2]))
            if sample:
                fields[header.index(sample)] = ".|."
            print(*fields, sep="\t", file=target)

    result = compare(tmp_path, vcf=vcf)
    paths = [tmp_path / f"axes.{pc}.pgs.txt" for pc in ("PC1", "PC3")]
    for pc, path in zip(("PC1", "PC3"), paths):
        for group in ("child", "parent", "transmitted"):
            assert result[pc][group]["max_abs"] < 1e-10
        with path.open() as f:
            scored = list(csv.DictReader(f, delimiter=" "))
        masked = {r["IID"] for r in scored if int(r["shared_n"]) == 199}
        assert masked == {"F003_C1", "F003_C2", "F003_C3", "F004_C1", "F004_C2", "F008_C1", "F008_C2"}
        reference = {r["family"]: r for r in table(tmp_path / "reference" / pc / "coverage.tsv")}
        for r in scored:
            independent = reference[r["FID"]]
            assert r["shared_metric"] == "loading"
            assert int(r["shared_total"]) == 200
            assert int(r["shared_n"]) == int(independent["n_used"])
            assert float(r["shared_mass"]) == pytest.approx(float(independent["loading_mass_fraction"]))

    # Read both axes in one call, in GRDR order, with a strict coverage check.
    ids, families = zip(*[(r["IID"], r["FID"]) for r in scored[::-1]])
    scores = read_scores(paths, ids, families, pcs=True)
    assert scores["axes"] == ["axes.PC1", "axes.PC3"]
    for j, pc in enumerate(("PC1", "PC3")):
        expected = {r["child"]: float(r[f"x_{pc}"]) for r in table(tmp_path / "reference" / pc / "scores.tsv")}
        np.testing.assert_allclose(scores["x"][:, j], [expected[i] for i in ids], atol=1e-10)
    with pytest.raises(ValueError, match="coverage"):
        read_scores(paths, ids, families, pcs=True, min_pc_coverage=1.)


def test_map_only_orientation(tmp_path):
    args = fixture(tmp_path)
    # Remove the deliberate phase switch in child a for this two-site HMM.
    args[0].write_text(args[0].read_text().replace("1|1\t0|1\t1|1\n", "1|1\t1|0\t1|1\n"))
    genetic = tmp_path / "map.tsv"
    genetic.write_text("chrom\tpos\tcm\n1\t1\t0\n1\t2\t1\n")
    stats = genotype_orientation(args[0], args[1], genetic, args[2], .9)
    assert stats["unresolved"] == 0
    rows, _ = project(*args)
    assert [r["t1_PC1"] for r in rows] == [1.5, .5]
