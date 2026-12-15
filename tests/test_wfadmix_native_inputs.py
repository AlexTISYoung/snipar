"""Concordance with SNIPar's observed pedigree and phenotype interfaces."""
import json
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pytest

from experiments.workbench_demo import generate
from snipar.scripts.pgs import cli
from snipar.wfadmix.estimate import score_rows
from snipar.wfadmix.native import add_relationships, relationship_rows
from experiments.pc_audit import transmission_variation
from experiments.pc_reference import parent_model, project


def run(*args):
    cli(["--transmission", *map(str, args)])


def inputs(tmp_path):
    generate(tmp_path)
    # Use the simulation's true parental roles independently of the blinded QC fixture.
    rows = score_rows(tmp_path / "samples.tsv")
    with (tmp_path / "ped").open("w") as ped, (tmp_path / "ages").open("w") as ages, \
            (tmp_path / "kin").open("w") as kin, (tmp_path / "phen").open("w") as ph, \
            (tmp_path / "cov").open("w") as cov:
        print("FID IID FATHER_ID MOTHER_ID", file=ped)
        print("IID age sex", file=ages)
        print("ID1\tID2\tInfType", file=kin)
        print("FID IID skip trait", file=ph)
        print("FID IID z", file=cov)
        for i, r in enumerate(reversed(rows)):
            iid = r["id"]
            f, name = iid.split("_")
            parents = [f+"_P2", f+"_P1"] if name.startswith("C") else ["0", "0"]
            print(f, iid, *parents, file=ped)
            print(iid, 2026-int(r["birth_year"]), "F" if name == "P1" else "M", file=ages)
            print(f, iid, "NA", r["y"], file=ph)
            print(f, iid, i % 13, file=cov)
        for r in score_rows(tmp_path / "pairs.tsv"):
            print(r["i.s"], r["j.s"], "PO" if float(r["ibd0"]) == 0 else "FS", sep="\t", file=kin)
    return ["--pedigree", tmp_path / "ped"], ["--king", tmp_path / "kin", "--agesex", tmp_path / "ages"]


def test_same_phase_score_fit_and_pgs_export(tmp_path):
    ped, king = inputs(tmp_path)
    fits = []
    for tag, source in (("known", ped), ("inferred", king)):
        d = tmp_path / tag
        run("phase", *source, "--vcf", tmp_path/"raw.vcf", "--map", tmp_path/"map.tsv", "--out", d)
        # Truth calls describe the original input order, so score that VCF directly.
        run("score", *source, "--vcf", tmp_path/"raw.vcf", "--map", tmp_path/"map.tsv",
            "--calls", tmp_path/"truth.tsv", "--sources", "A", "B", "--out", d/"score")
        scores = d/"score/scores.tsv"
        assert all(not r["y"] for r in score_rows(scores))
        common = ["--scores", scores, "--phenofile", tmp_path/"phen", "--baseline", "B"]
        run("fit", *common, "--axes", "A", "--phen", "trait", "--out", d/"raw.json")
        run("fit", *common, "--axes", "A", "--phen_index", 2, "--scale_phen", "--out", d/"sd.json")
        run("fit", *common, "--axes", "A", "--pheno", "trait", "--covar", tmp_path/"cov", "--out", d/"adj.json")
        raw, sd, adj = [json.loads((d/(s+".json")).read_text()) for s in ("raw", "sd", "adj")]
        assert sd["phenotype"]["matched_phenotypes"] == 88
        assert "SD per full" in sd["units"]
        assert adj["covariates"] == ["z"]
        for model, stats in raw["models"].items():
            for key in ("beta", "se"):
                np.testing.assert_allclose(stats[key], np.array(sd["models"][model][key]) *
                                           sd["phenotype"]["phenotype_sd"], atol=1e-10)
        run("pgs-export", *common, "--axis", "A", "--phen", "trait", "--covar", tmp_path/"cov",
            "--scale_phen", "--out", d/"export")
        assert json.loads((d/"export/audit.json").read_text())["retained_children"] == 88
        assert all(not r["y"] for r in score_rows(scores))
        fits.append((raw, sd, adj))
    assert (tmp_path/"known/phased.vcf").read_bytes() == (tmp_path/"inferred/phased.vcf").read_bytes()
    for a, b in zip(*fits):
        for name, info in a["models"].items():
            for key in ("beta", "se", "residual_ss"):
                np.testing.assert_allclose(info[key], b["models"][name][key], atol=1e-10)


def test_reference_pc_and_ancestry_transmissions_use_same_pedigree(tmp_path):
    _, king = inputs(tmp_path)
    loading = Path(__file__).parents[1]/"examples/wfadmix/examples/pc/loadings.tsv"
    d = tmp_path/"result"
    args = [*king, "--map", tmp_path/"map.tsv", "--vcf", tmp_path/"raw.vcf"]
    run("score", *args, "--calls", tmp_path/"truth.tsv", "--sources", "A", "B", "--out", d)
    rows, _ = project(tmp_path/"raw.vcf", read(tmp_path/"raw.vcf", *king), d/"orientation.tsv",
                      loading, "PC1", d/"pc")
    result = transmission_variation(rows, "PC1", d/"scores.tsv", "A")
    assert set(result["designs"]) == {"trios", "duos", "siblings"}


def test_keep_excludes_other_samples_without_losing_parents(tmp_path):
    ped, king = inputs(tmp_path)
    keep = tmp_path/"keep"
    keep.write_text("F001_C1\nF002_C1\nF003_C1\n")
    for j, src in enumerate((ped, king)):
        d = tmp_path/str(j)
        run("phase", *src, "--keep", keep, "--map", tmp_path/"map.tsv", "--vcf", tmp_path/"raw.vcf",
            "--out", d)
        with (d/"phased.vcf").open() as f:
            ids = set(next(s for s in f if s.startswith("#CHROM")).split()[9:])
        assert ids == {"F001_C1", "F001_P1", "F001_P2", "F002_C1", "F002_P1"}


def header(tmp_path):
    v = tmp_path/"vcf"
    v.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t01\t02\t03\t04\t05\n")
    return v


def read(v, *argv):
    p = ArgumentParser()
    add_relationships(p, legacy=True)
    return relationship_rows(p.parse_args(list(map(str, argv))), v)


def test_unknown_parents_do_not_imply_siblings_and_king_removes_duplicates(tmp_path):
    v = header(tmp_path)
    ped = tmp_path/"ped"
    ped.write_text("f 01 0 0\nf 02 0 0\nf 03 0 05\n")
    assert [r["child"] for r in read(v, "--pedigree", ped)] == ["03"]
    kin, ages = tmp_path/"kin", tmp_path/"ages"
    kin.write_text("ID1\tID2\tInfType\n01\t02\tDup/MZ\n01\t05\tPO\n03\t05\tPO\n")
    ages.write_text("IID age sex\n01 20 M\n02 20 M\n03 18 F\n05 40 F\n")
    rows = read(v, "--king", kin, "--agesex", ages)
    assert [(r["child"], r["parent1"], r["role1"]) for r in rows] == [("03", "05", "mother")]


@pytest.mark.parametrize("argv", [["--king", "file"], ["--agesex", "ages"], [],
                                   ["--pedigree", "a", "--families", "b"]])
def test_reject_incomplete_or_conflicting_options(tmp_path, argv):
    with pytest.raises(ValueError):
        read(header(tmp_path), *argv)


def test_overlapping_families_rejected(tmp_path):
    p = tmp_path/"ped"
    p.write_text("a 01 03 04\na 02 03 05\n")
    with pytest.raises(ValueError, match="shared"):
        read(header(tmp_path), "--pedigree", p)


def test_source_invariant_families_can_contribute_pc_variance():
    pc, ancestry = [], []
    for i in range(2):
        r = dict(family=str(i), child=f"c{i}", parent1=f"p{i}", parent2="")
        pc.append(dict(r, t1_PC1=.25, p1_PC1=0))
        ancestry.append(dict(r, t1_A=.1*i, p1_A=0, x_A=.1*i))
    result = transmission_variation(pc, "PC1", ancestry, "A")["pooled"]
    assert result["squared_alignment"] == pytest.approx(.5)
    assert result["by_max_abs_source_contrast"][0]["pc_ss_fraction"] == .5


def test_parent_outcome_only_uses_full_score_and_transmission(tmp_path):
    ped, _ = inputs(tmp_path)
    loading = Path(__file__).parents[1]/"examples/wfadmix/examples/pc/loadings.tsv"
    from snipar.read.phenotype import read_phenotype
    from snipar.wfadmix.estimate import fit_file
    from snipar.wfadmix.phase import genotype_orientation

    families = read(tmp_path/"raw.vcf", *ped)
    genotype_orientation(tmp_path/"raw.vcf", families, tmp_path/"map.tsv", tmp_path/"origins", .9)
    rows, _ = project(tmp_path/"raw.vcf", families, tmp_path/"origins", loading, "PC1", tmp_path/"pc")
    y = read_phenotype(str(tmp_path/"phen"), column="trait")
    model = parent_model(rows, dict(zip(y.ids, y.gts[:, 0])), "PC1", scale_phen=True)
    assert model["scale_phen"] and model["parents"] == 48
    assert fit_file(rows, ["PC1"])["models"]["pooled"]["status"] == "no eligible observations"


def test_grm_via_fit_cli_uses_standardized_trait(tmp_path):
    ped, _ = inputs(tmp_path)
    run("score", *ped, "--map", tmp_path/"map.tsv", "--vcf", tmp_path/"raw.vcf",
        "--calls", tmp_path/"truth.tsv", "--sources", "A", "B", "--out", tmp_path/"result")
    edges = tmp_path/"rel.seg"
    edges.write_text("ID1 ID2 relatedness\nF001_C1 F002_C1 0.2\n")
    flags = ["--scores", tmp_path/"result/scores.tsv", "--grm", edges, "--axes", "A", "--baseline", "B",
             "--phenofile", tmp_path/"phen", "--phen", "trait", "--scale_phen", "--variance-components", .1, .2, .7]
    for cmd in ("fit", "grm"):
        run(cmd, *flags, "--out", tmp_path/cmd)
    result = json.loads((tmp_path/"fit").read_text())
    assert "SD per full" in result["units"]
    assert result["graph"]["between_family_pairs"] == 1
    assert result == json.loads((tmp_path/"grm").read_text())


def test_standard_pedigree_reuse_and_missing_outcome_message(tmp_path):
    _, king = inputs(tmp_path)
    out = tmp_path/"inferred"
    run("workbench", "pedigree", *king, "--out", out)
    ped = out/"pedigree.txt"
    assert ped.read_text().splitlines()[0].split() == ["FID", "IID", "FATHER_ID", "MOTHER_ID"]
    assert read(tmp_path/"raw.vcf", *king) == read(tmp_path/"raw.vcf", "--pedigree", ped)
    run("score", "--pedigree", ped, "--map", tmp_path/"map.tsv", "--vcf", tmp_path/"raw.vcf",
        "--calls", tmp_path/"truth.tsv", "--sources", "A", "B", "--out", out)
    with pytest.raises(ValueError, match="--phenofile"):
        run("fit", "--scores", out/"scores.tsv", "--axes", "A", "--baseline", "B", "--out", out/"fit")
