"""GRDR and robust GWAS on the same SNIPar files and synthetic families."""
from contextlib import ExitStack
import json
from types import SimpleNamespace

import numpy as np
import pytest

from snipar import rdr, rdr_inputs
from snipar.imputation.duo_transmit import prepare_duo_transmissions
from snipar.rdr_reml_design import families
from snipar.rdr_rg_cli import load_outcomes
from snipar.rdr_snp_matrices import FamilyRoster
from snipar.read.family import observed_family_rows
from snipar.scripts.rdr import main
from snipar.vcf import _PhasedWriter


@pytest.mark.parametrize("header", ["", "FID IID FATHER_ID MOTHER_ID\n"])
def test_native_family_roles_and_blocks(tmp_path, header):
    # Spouses have their children's FID. Half-siblings and multiple
    # generations share blocks but only actual full siblings share a mean.
    text = ("a 01 0 0\na 02 0 0\na 03 01 02\na 04 01 02\na 05 01 99\n"
            "b 06 03 0\nc 07 98 0\nc 08 98 0\nd 09 98 97\n0 10 0 0\n0 11 0 0\n")
    ped = tmp_path / "ped"
    ped.write_text(header + text)
    native = np.array([row.split() for row in text.splitlines()])
    ids = list(native[:, 1])
    expected = observed_family_rows(native, ids, None, True)[0]
    r = FamilyRoster(ids, ped)
    assert set(r.ids) == set(expected[:, 1]) == set(ids) - {"01", "02", "09"}
    home, block = dict(zip(r.ids, r.family)), dict(zip(r.ids, r.block))
    assert home["03"] == home["04"] != home["05"]
    assert home["10"] == home["11"]
    assert block["03"] == block["05"] == block["06"] != block["07"]
    assert r.dependency_block_conflicts == 0
    assert families(ped, ids)[home["03"]][0] == ("02", "01")
    assert ("05", "01") in r.one_parent_child_parent_ids
    assert tuple(sorted((home["03"], home["06"]))) in r.exclusions
    ped.write_text(header + "\n".join(reversed(text.splitlines())))
    assert list(FamilyRoster(ids, ped).ids) == list(r.ids)
    assert list(FamilyRoster(ids, ped).block) == list(r.block)


@pytest.mark.parametrize("text", ["a x p m\nb x q r", "a x x m", "a x m m",
                                 "FID IID MOTHER_ID FATHER_ID\na x m p"])
def test_reject_bad_pedigree(tmp_path, text):
    path = tmp_path / "ped"
    path.write_text(text)
    with pytest.raises(ValueError):
        list(rdr_inputs.pedigree_rows(path))


def test_phenotypes_covariates_and_keep(tmp_path):
    y, covar, keep = [tmp_path / f for f in ("y", "x", "keep")]
    y.write_text("FID IID ht wt\na 01 1 4\na 02 2 5\nb 03 3 NA\nc 04 4 8\n")
    covar.write_text("IID age male\n03 45 1\n02 39 0\n01 20 1\n")
    keep.write_text("01\n03\n04\n")
    ids = ["03", "01", "02", "04"]
    args = rdr_inputs.resolve_columns(SimpleNamespace(keep=keep, covar=covar, covariates=[]))
    assert args.covariates == ["age", "male"]
    yy, xx = rdr.phenotypes(SimpleNamespace(ids=ids), y, "ht", args.covariates, keep=keep, covar=covar)
    np.testing.assert_equal(yy, [3, 1, np.nan, np.nan])
    np.testing.assert_equal(xx[:2], [[45, 1], [20, 1]])
    traits, _, vals, x = load_outcomes(y, ids, args.covariates, keep=keep, covar=covar)
    assert traits == ["ht", "wt"]
    np.testing.assert_equal(vals[:2], [[3, np.nan], [1, 4]])
    np.testing.assert_equal(x, xx)
    covar.write_text("IID age male\n01 20 1\n01 21 0\n")
    with pytest.raises(ValueError, match="Duplicate"):
        rdr.phenotypes(SimpleNamespace(ids=ids), y, "ht", args.covariates, covar=covar)


def panel(root, chromosome=1, reverse=False):
    ids = ["d", "m", "a", "b", "p"]
    a = np.zeros((48, 5, 2), np.int8)
    # D inherited copy 1 from mother. Full siblings A and B carry the
    # father's transmission on opposite input haplotype slots.
    for j, calls in enumerate(a):
        allele = j % 2
        calls[:] = [[1-allele, allele], [allele, allele],
                    [allele, 1-allele], [1-allele, allele], [allele, allele]]
        if j in (15, 16, 25, 27):
            calls[[1, 4], 1] = 1-allele
    if reverse:
        ids, a = ids[::-1], a[:, ::-1]
    with ExitStack() as stack:
        writer = _PhasedWriter(stack, root / f"g{chromosome}", [k.encode() for k in ids])
        out = stack.enter_context((root / f"g{chromosome}.vcf").open("w"))
        out.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                  + "\t".join(ids) + "\n")
        for j, h in enumerate(a):
            marker = f"x{chromosome}_{j}"
            writer.write(str(chromosome).zfill(2).encode(), 100*j+1, marker.encode(), b"A", b"C",
                         h[:, 0].copy(), h[:, 1].copy())
            out.write(f"{chromosome}\t{100*j+1}\t{marker}\tA\tC\t.\tPASS\t.\tGT\t"
                      + "\t".join(f"{u}|{v}" for u, v in h) + "\n")
        writer.finish()
    (root / "ped").write_text("FID IID FATHER_ID MOTHER_ID\nA a p 0\nA b p 0\nD d 0 m\n")
    (root / f"map{chromosome}").write_text("pposition gposition\n10 0\n4850 0.01\n")
    return a


def test_both_formats_match_robust_transmissions_and_sibling_correction(tmp_path):
    a = panel(tmp_path)
    panel(tmp_path, 2, reverse=True)
    origin_map = str(tmp_path / "map@")
    with prepare_duo_transmissions(tmp_path / "g1.bgen", [2, 3, 0], [4, 4, 1], np.arange(48),
                                   mapfile=origin_map, batch_size=3) as table:
        alt = 1 - table.read(np.arange(48)).T
    assert np.isfinite(alt).all()
    g = a.sum(axis=2)
    freq = g.mean(axis=1) / 2
    scale = np.sqrt(2 * freq * (1 - freq))
    z = np.zeros((48, 3))
    z[:, :2] = (g[:, 2:4] - g[:, 2:4].mean(axis=1)[:, None]
                + (alt[:, :2].mean(axis=1) - g[:, 4]/2)[:, None])
    z[:, 2] = alt[:, 2] - g[:, 1]/2
    z /= scale[:, None]
    assert np.any(z)
    (tmp_path / "origins").write_text(
        "child_id\tparent_id\tchrom\tstart_bp\tend_bp\thap\n" +
        "".join(f"{k}\t{p}\t{c}\t0\t9000\t{copy}\n" for c in (1, 2)
                for k, p, copy in [("a", "p", 0), ("b", "p", 1), ("d", "m", 1)]))
    bgen = ["--bgen", str(tmp_path / "g@")]
    vcf = ["--vcf", str(tmp_path / "g@.vcf")]
    opts = ["--map", origin_map]
    for tag, flags in [("raw", bgen+opts), ("vcf", vcf+opts),
                       ("separate", vcf + ["--phase-bgen", str(tmp_path / "g@")] + opts),
                       ("manual", bgen + ["--origins", str(tmp_path / "origins")]),
                       ("none", bgen + ["--no-auto-origins"])]:
        folder = tmp_path / tag
        main(["snp-grm", *flags, "--pedigree", str(tmp_path / "ped"), "--block-size", "5",
              "--min_maf", "0.01", "--out", str(folder)])
        metadata = json.loads((folder / "manifest.json").read_text())
        summary = metadata["bins"][0]
        assert summary["markers"] == 96
        assert summary["supported_duo_family_loci"] == (0 if tag == "none" else 192)
        np.testing.assert_array_equal(np.load(folder / "ids.npy"), ["a", "b", "d"])
        q = np.load(folder / "common/Q.npy")
        np.testing.assert_allclose(q, 0 if tag == "none" else z.T @ z / 48, atol=1e-6)
        np.testing.assert_allclose(np.load(folder / "common/K.npy"),
                                   np.load(tmp_path / "raw/common/K.npy"), atol=1e-6)


def test_one_map_for_grdr_duohmm_and_cm_mask(tmp_path, monkeypatch):
    from snipar.imputation import duo_transmit

    panel(tmp_path)
    panel(tmp_path, 2)
    (tmp_path / "map2").write_text("pposition gposition\n10 0\n4850 0.02\n")
    (tmp_path / "both.map").write_text(
        "1 a 0 10\n2 a 0 10\nchr1 b 0.01 4850\nchr2 b 0.02 4850\n")
    (tmp_path / "mask").write_text("chrom\tstart_cm\tend_cm\n1\t0\t0.005\n2\t0\t0.005\n")
    seen = []
    original = duo_transmit.recombination_probabilities

    def capture(pos, cm):
        seen.append(np.diff(cm))
        return original(pos, cm)

    monkeypatch.setattr(duo_transmit, "recombination_probabilities", capture)
    for name, path in [("named", "map@"), ("plink", "both.map")]:
        folder = tmp_path / name
        seen.clear()
        main(["snp-grm", "--bgen", str(tmp_path / "g@"), "--pedigree", str(tmp_path / "ped"),
              "--map", str(tmp_path / path), "--genome-build", "GRCh37",
              "--mask", str(tmp_path / "mask"), "--block-size", "7", "--out", str(folder)])
        meta = json.loads((folder / "manifest.json").read_text())
        assert meta["parental_origin"]["map_source"] == "supplied"
        assert meta["bins"][0]["markers"] == 24 + 12
        assert len(seen) == 2
        for distances, span in zip(seen, [0.01, 0.02]):
            np.testing.assert_allclose(distances, span * 100 / 4840)
    for kernel in ("K.npy", "Q.npy"):
        np.testing.assert_array_equal(np.load(tmp_path / "named/common" / kernel),
                                      np.load(tmp_path / "plink/common" / kernel))


def test_automatic_origin_uses_ibd_default_map(tmp_path, monkeypatch):
    from snipar import ibd
    from snipar.imputation import duo_transmit

    panel(tmp_path, 22)
    original = duo_transmit.recombination_probabilities
    seen = []

    def capture(pos, cm):
        expected = ibd._ibd_map(SimpleNamespace(bed=False), 22, pos, None)
        np.testing.assert_allclose(np.diff(cm), np.diff(expected))
        seen.append(len(pos))
        return original(pos, cm)

    monkeypatch.setattr(duo_transmit, "recombination_probabilities", capture)
    args = ["snp-grm", "--bgen", str(tmp_path / "g22"), "--pedigree", str(tmp_path / "ped")]
    main([*args, "--out", str(tmp_path / "default")])
    assert seen == [48]
    with pytest.raises(ValueError, match="GRCh37"):
        main([*args, "--genome-build", "GRCh37", "--out", str(tmp_path / "wrong_build")])


def test_phased_run_without_bins_and_with_shared_gwas_files(tmp_path):
    from test_rdr import check
    from test_rdr_snp_pipeline import rows, simulate_panel
    from snipar.vcf import convert_vcf

    check(tmp_path, nclans=12)
    simulate_panel(tmp_path)
    people = rows(tmp_path / "ph")
    ped = rows(tmp_path / "ped")
    (tmp_path / "family").write_text("FID IID FATHER_ID MOTHER_ID\n" + "".join(
        "{family_id} {child_id} {father_id} {mother_id}\n".format(**r) for r in ped))
    (tmp_path / "height").write_text("IID height\n" + "".join("{id} {y}\n".format(**r) for r in people))
    (tmp_path / "age").write_text("FID IID age\n" + "".join("x {id} {age}\n".format(**r) for r in people[::-1]))
    (tmp_path / "keep").write_text("\n".join(r["id"] for r in people[1:]))
    panel = convert_vcf(tmp_path / "chip.vcf", tmp_path / "converted", output="phased")
    base = ["--bgen", panel.bgen, "--pedigree", str(tmp_path / "family"), "--min_maf", "0.01"]
    phen = ["--phenotypes", str(tmp_path / "height"), "--pheno", "height",
            "--covar", str(tmp_path / "age"), "--keep", str(tmp_path / "keep")]
    rhe = ["snp-rhe", *base, *phen, "--between-only"]
    main([*rhe, "--out", str(tmp_path / "fit")])
    qc = json.loads((tmp_path / "fit/fit.json").read_text())
    assert qc["n"] == len(people) - 1
    assert qc["marker_scans"] == 2 and qc["sampling_model"] == "fitted_genomic"
    assert qc["fitted_component_se"]["feature_replay_verified"]
    fit = rows(tmp_path / "fit/fitted_components.tsv")
    assert len(fit) == 1 and fit[0]["parameter"] == "snp_sum"
    assert np.isfinite(float(fit[0]["fitted_se"]))
    meta = json.loads((tmp_path / "fit/manifest.json").read_text())
    assert meta["parental_origin"]["method"] == "duoHMM"
    assert meta["parental_origin"]["map_source"] == "deCODE_GRCh38"
    assert meta["bins"][0]["supported_duo_family_loci"] > 0
    assert meta["children"] == len(people)
    assert meta["result"]["sampling_se_file"] == "fitted_components.tsv"
    main(["snp-grm", *base, "--out", str(tmp_path / "kernels")])
    stored = ["snp-fit", "--matrices", str(tmp_path / "kernels"), "--pedigree", str(tmp_path / "family"),
              *phen, "--between-only"]
    main([*stored, "--out", str(tmp_path / "exact")])
    exact = {r["parameter"]: r for r in rows(tmp_path / "exact.estimates.tsv")}
    assert float(exact["snp_sum"]["h2"]) == pytest.approx(float(fit[0]["h2"]), abs=1e-6)
    assert json.loads((tmp_path / "exact.qc.json").read_text())["se_method"] == "fitted_genomic"
    exact_se = rows(tmp_path / "exact.fitted_components.tsv")
    assert float(exact_se[0]["fitted_se"]) == pytest.approx(float(fit[0]["fitted_se"]), abs=1e-6)

    # Explicit historical flags reproduce the new defaults. The working
    # option skips covariance fitting without changing point estimates.
    for cmd, name, sep, expected in ((rhe, "fit", "/", fit), (stored, "exact", ".", exact_se)):
        legacy = tmp_path / (name + "_legacy")
        quick = tmp_path / (name + "_quick")
        main([*cmd, "--fitted-component-se", "--out", str(legacy)])
        legacy_rows = rows(tmp_path / (legacy.name + sep + "fitted_components.tsv"))
        assert len(legacy_rows) == 1 and legacy_rows[0]["parameter"] == "snp_sum"
        for field in ("h2", "fitted_se", "trace_mcse"):
            assert float(legacy_rows[0][field]) == pytest.approx(float(expected[0][field]))
        main([*cmd, "--working-se", "--out", str(quick)])
        assert not (tmp_path / (quick.name + sep + "fitted_components.tsv")).exists()
        working = rows(tmp_path / (quick.name + sep + "estimates.tsv"))
        point = next(r["h2"] for r in working if r["parameter"] == "snp_sum")
        assert float(point) == pytest.approx(float(expected[0]["h2"]))
        with pytest.raises(SystemExit) as exc:
            main([*cmd, "--working-se", "--fitted-component-se", "--out", str(tmp_path / "bad")])
        assert exc.value.code == 2
    one = json.loads((tmp_path / "fit_quick/fit.json").read_text())
    assert one["marker_scans"] == 1 and "fitted_component_se" not in one
    assert one["sampling_model"] == "sibship_working"
    assert json.loads((tmp_path / "exact_quick.qc.json").read_text())["se_method"] == "gaussian_working"


def test_unphased_vcf_king_and_interchange(tmp_path):
    from snipar.genotype_cli import load_analysis_pedigree
    from snipar.read.phenotype import read_phenotype
    from snipar.scripts import gwas, pgs

    panel(tmp_path)
    vcf = tmp_path / "g1.vcf"
    vcf.write_text(vcf.read_text().replace("|", "/"))
    king, ages = tmp_path / "kin", tmp_path / "ages"
    king.write_text("ID1\tID2\tInfType\na\tb\tFS\na\tp\tPO\nb\tp\tPO\nd\tm\tPO\n")
    ages.write_text("IID age sex\na 20 F\nb 21 M\nd 22 F\np 53 M\nm 54 F\n")
    main(["snp-grm", "--vcf", str(vcf), "--king", str(king), "--agesex", str(ages),
          "--out", str(tmp_path / "cache")])
    meta = json.loads((tmp_path / "cache/manifest.json").read_text())
    assert meta["parental_origin"]["unphased_chromosomes"] == [1]
    assert meta["bins"][0]["supported_duo_family_loci"] == 0
    ped = tmp_path / "cache/pedigree.tsv"
    args = gwas.parser.parse_args(["trait", "--pedigree", str(ped), "--pheno", "height"])
    assert args.phen == "height"
    assert pgs.parser.parse_args(["out", "--pgs", "scores", "--pheno", "height"]).phen == "height"
    stored, _ = load_analysis_pedigree(args)
    parent = {iid: (father, mother) for _, iid, father, mother in stored}
    assert parent["a"][0] == "p" and parent["d"][1] == "m"
    out = tmp_path / "phenotypes.tsv"
    out.write_text("id\theight\n001\t1.2\n002\tNA\n")
    np.testing.assert_array_equal(read_phenotype(out).ids, ["001"])


def test_segment_and_snp_rosters_match_with_native_files(tmp_path):
    from test_rdr import check
    from test_rdr_snp_pipeline import rows

    check(tmp_path, nclans=12)
    ped = rows(tmp_path / "ped")
    f = tmp_path / "family"
    f.write_text("FID IID FATHER_ID MOTHER_ID\n" + "".join(
        "{family_id} {child_id} {father_id} {mother_id}\n".format(**r) for r in ped)
        + "extra untyped p m\n")
    typed = [r["id"] for r in rows(tmp_path / "gen")]
    ids = tmp_path / "typed"
    ids.write_text("\n".join(typed))
    main(["design", "--pedigree", str(f), "--genotyped", str(ids),
          "--segments", str(tmp_path / "seg"), "--mask", str(tmp_path / "mask"),
          "--origins", str(tmp_path / "orig"), "--out", str(tmp_path / "native")])
    new = rdr.load_design(tmp_path / "native", memory=True)
    old = rdr.load_design(tmp_path / "out", memory=True)
    np.testing.assert_array_equal(old.ids, new.ids)
    assert new.metadata["cross_pairs"] == old.metadata["cross_pairs"]
    assert set(FamilyRoster(typed, f).ids) == set(old.ids)
    assert new.metadata["blocks"] != old.metadata["blocks"]
    y = tmp_path / "height"
    y.write_text("FID IID height age\n" + "".join("F {id} {y} {age}\n".format(**r)
                                                      for r in rows(tmp_path / "ph")))
    base = ["--phenotypes", str(y), "--pheno", "height", "--covariates", "age"]
    main(["plan", "--pedigree", str(f), "--genotyped", str(ids), *base, "--out", str(tmp_path / "plan.json")])
    assert "height" in json.loads((tmp_path / "plan.json").read_text())["traits"]
    main(["screen", "--pedigree", str(f), "--genotyped", str(ids), *base, "--min-n", "2",
          "--out", str(tmp_path / "screen")])
    assert (tmp_path / "screen/eligible_traits.txt").read_text().split() == ["height"]


def test_named_pedigree_without_blocks_and_missing_bgen_chromosome(tmp_path):
    from test_rdr_bgen import write
    from snipar.rdr_bgen import phased_bgen

    ped = tmp_path / "families"
    ped.write_text("family_id child_id mother_id father_id\nA a m p\nA b m p\nB d m q\n")
    r = FamilyRoster(["a", "b", "d", "m"], ped)
    assert len(set(r.block)) == 1 and len(set(r.family)) == 2
    assert r.one_parent_child_parent_ids == [("a", "m"), ("b", "m"), ("d", "m")]
    write(tmp_path / "in22.bgen", chrom="")
    (tmp_path / "map22").write_text("pposition gposition\n1 0\n40 0.01\n")
    _, blocks = phased_bgen([tmp_path / "in@"], 2, duos=[("a", "m")], origin_map=tmp_path / "map@")
    assert [s for b in blocks for s in b.chrom] == ["22"] * 3
