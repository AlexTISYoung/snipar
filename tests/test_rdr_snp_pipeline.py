"""Direct phased GT -> SNP-only and joint analysis on the native founder-IBD fixture."""
import csv
import json

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from snipar.rdr_reml_grm import build
from snipar.scripts.rdr import main


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def simulate_panel(path):
    # Each IBD equivalence class receives one allele per SNP. This produces a
    # new SNP panel on the exact meioses in the segment/design reference test.
    ids = [r["id"] for r in rows(path / "gen")]
    offset = {key: 2 * i for i, key in enumerate(ids)}
    ends = [[] for _ in range(6)]
    for r in rows(path / "seg"):
        if r["id1"] not in offset or r["id2"] not in offset:
            continue
        for interval in range(6):
            if float(r["start_cm"]) <= interval + .5 < float(r["end_cm"]):
                ends[interval].append((offset[r["id1"]] + int(r["hap1"]),
                                       offset[r["id2"]] + int(r["hap2"])))
    rng = np.random.default_rng(8922)
    with (path / "chip.vcf").open("w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
        out.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *ids]) + "\n")
        for interval, pairs in enumerate(ends):
            shape = (2 * len(ids), 2 * len(ids))
            graph = sparse.csr_matrix((np.ones(len(pairs)), np.asarray(pairs).T), shape=shape)
            nfounders, labels = connected_components(graph, directed=False)
            for j in range(8):
                alleles = rng.binomial(1, rng.uniform(.22, .48), nfounders)[labels].reshape(-1, 2)
                calls = [f"{a}|{b}" for a, b in alleles]
                pos = interval * 100 + 10 + j
                out.write("\t".join(["1", str(pos), f"v{pos}", "A", "C", ".", "PASS", ".", "GT", *calls]) + "\n")
    # Use base pairs with the same half-open interval semantics as native cM.
    with (path / "orig.bp").open("w") as out:
        out.write("child_id\tparent_id\tchrom\tstart_bp\tend_bp\thap\n")
        for r in rows(path / "orig"):
            out.write("\t".join([r["child_id"], r["parent_id"], "1",
                                  str(100 * int(r["start_cm"])), str(100 * int(r["end_cm"])), r["hap"]]) + "\n")


def test_joint_and_snp_only_from_phased_genotypes(tmp_path):
    from test_rdr import check
    # Retain an estimable trio likelihood on each of the three deletions.
    check(tmp_path,nclans=48)
    simulate_panel(tmp_path)
    hbd = tmp_path / "hbd"
    hbd.write_text("id\tchrom\tstart_cm\tend_cm\n")
    grm = tmp_path / "ibd.npz"
    build(tmp_path / "gen", tmp_path / "seg", tmp_path / "mask", hbd, grm)
    bundle = tmp_path / "array"
    main(["snp-grm", "--vcf", str(tmp_path / "chip.vcf"), "--pedigree", str(tmp_path / "ped"),
          "--origins", str(tmp_path / "orig.bp"), "--out", str(bundle)])
    panel = json.loads((bundle / "manifest.json").read_text())["bins"][0]
    assert panel["markers"] == 48
    assert panel["supported_duo_family_loci"] > 0

    traits = ["--phenotypes", str(tmp_path / "ph"), "--trait", "y", "--covariates", "age",
              "--jackknife-groups", "3"]
    observed_ibd = ["--design", str(tmp_path / "out"), "--grm", str(grm)]
    panel_fit = ["snp-fit", "--matrices", str(bundle), "--common-bins", "common"]
    main([*panel_fit, *traits, "--out", str(tmp_path / "snp")])
    main([*panel_fit, *traits, *observed_ibd, "--out", str(tmp_path / "joint")])
    main(["joint12", *traits, *observed_ibd, "--out", str(tmp_path / "reference")])
    assert not (tmp_path / "joint.fitted_components.tsv").exists()
    assert json.loads((tmp_path / "joint.qc.json").read_text())["se_method"] == "pedigree_jackknife"

    main([*panel_fit, *traits, *observed_ibd, "--jackknife-groups", "0",
          "--working-se", "--out", str(tmp_path / "working")])
    working = {r["parameter"]: r for r in rows(tmp_path / "working.estimates.tsv")}
    cov = {r["parameter"]: r for r in rows(tmp_path / "working.covariance.tsv")}
    np.testing.assert_allclose(float(working["total"]["se"])**2,
                               float(cov["residual_ibd"]["residual_ibd"]) +
                               float(cov["common_snp"]["common_snp"]) +
                               2 * float(cov["common_snp"]["residual_ibd"]))
    assert float(working["total"]["se"]) > 0
    assert len(rows(tmp_path / "working.jackknife.tsv")) == 1
    np.testing.assert_allclose(float(working["total"]["h2"]),
                               float(rows(tmp_path / "joint.jackknife.tsv")[0]["total"]))

    main([*panel_fit, *traits, *observed_ibd, "--jackknife-groups", "0",
          "--also-snp-only", "--fitted-component-se", "--fitted-total",
          "--component-covariance", "phenotype", "--tile-mib", "2", "--fitted-score-weights",
          "--out", str(tmp_path / "paired")])
    paired = {r["parameter"]: r for r in rows(tmp_path / "paired.fitted_components.tsv")}
    assert "conditional_minus_snp_only" in paired
    assert rows(tmp_path / "paired.fitted_weights.tsv")
    assert rows(tmp_path / "paired.fitted_correlation.tsv")
    assert rows(tmp_path / "paired.fitted_covariance.tsv")
    np.testing.assert_allclose(float(paired["total"]["h2"]), float(working["total"]["h2"]))
    np.testing.assert_allclose(float(paired["snp_only"]["h2"]),
                               float(rows(tmp_path / "snp.jackknife.tsv")[0]["snp_sum"]))
    snp = rows(tmp_path / "snp.jackknife.tsv")
    joint = rows(tmp_path / "joint.jackknife.tsv")
    native = json.loads((tmp_path / "reference.qc.json").read_text())
    assert len(joint) == len(snp) == 4
    np.testing.assert_allclose([float(v["ibd_grdr"]) for v in joint[1:]],
                               native["jackknife_h2"]["joint12"], atol=1e-8)
    reference = next(v for v in rows(tmp_path / "reference.estimates.tsv") if v["method"] == "joint12")
    estimates = {r["parameter"]: r for r in rows(tmp_path / "joint.estimates.tsv")}
    np.testing.assert_allclose(float(estimates["ibd_grdr"]["h2"]), float(reference["h2"]), atol=1e-8)
    np.testing.assert_allclose(float(estimates["ibd_grdr"]["se"]), float(reference["jackknife_se"]), atol=1e-8)
    for s, g in zip(snp, joint, strict=True):
        np.testing.assert_allclose(float(s["vp"]), float(g["vp"]))
        np.testing.assert_allclose(float(g["total"]), float(g["common_snp"]) + float(g["residual_ibd"]))
        assert "total" not in s
    correlation = rows(tmp_path / "joint.correlation.tsv")
    common = next(r for r in correlation if r["parameter"] == "common_snp")
    expected = np.corrcoef([[float(v[k]) for v in joint[1:]] for k in ("common_snp", "total")])[0, 1]
    np.testing.assert_allclose(float(common["total"]), expected)


def test_fixed_ibd_operator_on_reduced_designs(tmp_path):
    from snipar import rdr
    from snipar.rdr_snp_ibd import IBDAnchor
    from test_rdr import check

    check(tmp_path)
    all_ped = rows(tmp_path / "ped")
    genotyped = {row["id"] for row in rows(tmp_path / "gen")}
    hbd = tmp_path / "hbd"
    hbd.write_text("id\tchrom\tstart_cm\tend_cm\n")
    rng = np.random.default_rng(1147)
    for tag, family_kinds in (("sibs", ("f0", "f5")), ("trios", ("f2", "f4"))):
        out = tmp_path / tag
        out.mkdir()
        ped = [r for r in all_ped if r["family_id"].endswith(family_kinds)]
        with (out / "ped").open("w") as handle:
            writer = csv.DictWriter(handle, list(ped[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(ped)
        cohort = {r[k] for r in ped for k in ("child_id", "mother_id", "father_id")}
        (out / "gen").write_text("id\n" + "\n".join(sorted(genotyped & cohort)) + "\n")
        main(["design", "--pedigree", str(out / "ped"), "--genotyped", str(out / "gen"),
              "--segments", str(tmp_path / "seg"), "--mask", str(tmp_path / "mask"),
              "--out", str(out / "design.sqlite")])
        build(out / "gen", tmp_path / "seg", tmp_path / "mask", hbd, out / "kin.npz")
        provider = IBDAnchor(out / "design.sqlite", out / "kin.npz")
        design = rdr.load_design(out / "design.sqlite")
        order = rng.permutation(len(design.ids))
        ids = design.ids[order]
        families = [provider.family[i] for i in ids]
        y, x = rdr.phenotypes(design, tmp_path / "ph", "y", ["age"])
        _, first, info = provider.for_roster(ids, y[order], x[order], families)
        _, second, _ = provider.for_roster(ids, rng.normal(size=len(y)), x[order], families)
        np.testing.assert_allclose(first, second, atol=2e-10)
        np.testing.assert_allclose(first @ np.column_stack((np.ones(len(y)), x[order])), 0, atol=1e-9)
        np.testing.assert_allclose(first, first.T, atol=2e-10)
        if tag == "sibs":
            assert set(info["components"]) == {"within", "within_sum", "sib_sib", "sibship_fisher", "contrast_reml"}
        else:
            assert info["components"] == ["rdr_fisher"]


def test_sibling_he_ibd_anchor_and_matched_reference(tmp_path):
    from types import SimpleNamespace

    from test_rdr import check
    from snipar import rdr
    from snipar.rdr_power import cli
    from snipar.rdr_power.converged import BlockREML
    from snipar.rdr_power.sibship import SibshipDesign
    from snipar.rdr_snp_fit import load_bundle

    check(tmp_path)
    simulate_panel(tmp_path)
    hbd = tmp_path / "empty-hbd"
    hbd.write_text("id\tchrom\tstart_cm\tend_cm\n")
    grm, bundle = tmp_path / "kin.npz", tmp_path / "chip"
    build(tmp_path / "gen", tmp_path / "seg", tmp_path / "mask", hbd, grm)
    main(["snp-grm", "--vcf", str(tmp_path / "chip.vcf"), "--pedigree", str(tmp_path / "ped"),
          "--origins", str(tmp_path / "orig.bp"), "--out", str(bundle)])
    weights = dict(sibling_reml=.85, sib_duo=.05, duo_duo=.07, duo_trio=.03)
    manifest = tmp_path / "weights.json"
    manifest.write_text(json.dumps(dict(denominator="qr", weights={"sibling_one_parent": weights})))

    db = tmp_path / "out"
    data, _ = cli.read_edges(db, rdr.load_design(db, memory=False))
    _, roster, _, blocks, _ = load_bundle(bundle)
    y, x = rdr.phenotypes(SimpleNamespace(ids=roster), tmp_path / "ph", "y", ["age"])
    measured = np.flatnonzero(np.isfinite(y) & np.isfinite(x).all(axis=1))
    group = cli.jackknife_groups(blocks[measured], 3)
    for kind, mix in [("sibling", {"sibling_reml": 1.}), ("sibling_one_parent", weights)]:
        args = ["snp-fit", "--matrices", str(bundle), "--common-bins", "common",
                "--design", str(db), "--grm", str(grm), "--phenotypes", str(tmp_path / "ph"),
                "--trait", "y", "--covariates", "age", "--jackknife-groups", "3",
                "--ibd-anchor", kind, "--out", str(tmp_path / kind)]
        if kind == "sibling_one_parent":
            args += ["--ibd-anchor-weights", str(manifest)]
        main(args)
        records = rows(tmp_path / (kind + ".jackknife.tsv"))
        assert len(records) == 4
        for row in records:
            label = row["replicate"]
            take = measured if label == "full" else measured[group != int(label)]
            ids = roster[take]
            fixed = np.column_stack((np.ones(len(take)), x[take]))
            e = y[take] - fixed @ np.linalg.lstsq(fixed, y[take], rcond=None)[0]
            vp = e @ e / len(e)
            groups = SibshipDesign.from_sqlite(db, ids).groups
            root = BlockREML(groups, fixed, y[take]).fit((.4, .1, .5), ("a", "h", "e"), return_kernel=True)
            h = mix["sibling_reml"] * root["coefficients"]["a"] / vp
            bank, *_ = cli.bank(data, None, ids, strict=False)
            h += sum(w * bank[cli.BASIC.index(k)].values(e) / vp for k, w in mix.items() if k != "sibling_reml")
            np.testing.assert_allclose(float(row["ibd_anchor_only"]), h, atol=2e-8)
            np.testing.assert_allclose(float(row["total"]), float(row["common_snp"]) + float(row["residual_ibd"]))
            assert "ibd_grdr" not in row
