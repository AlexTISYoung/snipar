"""Direct allele-count examples, grouped relationships and end-to-end VCF/PLINK readers."""
import csv
import json
from pathlib import Path

import numpy as np
import pytest

from snipar.rdr_snp_matrices import (
    SNPBlock,
    build_snp_grms,
    excluded_family_pairs,
    maf_ld_groups,
    main,
)


def pedigree(tmp_path):
    path = tmp_path / "ped.tsv"
    family = [
        ("a", "a0", "u", "v", "x"),
        ("a", "a1", "u", "v", "x"),
        ("b", "b0", "pb", "w", "y"),
        ("b", "b1", "pb", "w", "y"),
        ("c", "c0", "pc", "mc", "z"),
        ("d", "d0", "pd", "q", "d"),
    ]
    path.write_text(
        "family_id\tchild_id\tmother_id\tfather_id\tblock_id\n"
        + "".join("\t".join(x) + "\n" for x in family)
    )
    return path


def inputs():
    ids = ["a0", "a1", "b0", "b1", "c0", "d0", "pb", "pc", "mc", "pd"]
    g = np.array(
        [
            [0, 2, 1, 2, 1, 1, 1, 0, 2, 1],
            [2, 1, 1, 0, 0, 2, 1, 0, 1, 2],
            [-1, 2, 1, 2, 2, 0, -1, -1, 2, 1],
        ],
        np.int8,
    )
    hp = np.stack((g // 2, g - g // 2), axis=2)
    side = np.full(g.shape, -1, dtype=np.int8)
    side[0, [2, 3, 5]] = [1, 0, 0]  # 1 and 1 transmitted by b sibs; 0 by d
    side[1, [3, 5]] = [1, 0]  # b0 unsupported, so b siblings use whole-dosage contrast
    side[2, [2, 3]] = [0, 1]  # Directly typed parent pb is missing: b fallback
    return ids, g, hp, side


def test_hand_enumeration_and_bins(tmp_path):
    ids, g, hp, side = inputs()
    block = SNPBlock(["a", "b", "c"], ["1"] * 3, [10, 20, 30], g, hp, side)
    out = tmp_path / "out"
    manifest = build_snp_grms(
        [block],
        ids,
        pedigree(tmp_path),
        out,
        variant_bins={"a": "lo", "b": "hi", "c": "lo"},
        min_call_rate=0.2,
    )
    expect = np.array(
        [[-1, 1, 0, 1, 0, -0.5], [0.5, -0.5, 0.5, -0.5, -0.5, 0], [0, 0, -0.5, 0.5, 0, 0]]
    )
    p = np.where(g >= 0, g, 0).sum(axis=1) / (2 * (g >= 0).sum(axis=1))
    scale = np.sqrt(2 * p * (1 - p))[:, None]
    x = np.where(g[:, :6] >= 0, g[:, :6] - 2 * p[:, None], 0) / scale
    z = expect / scale
    np.testing.assert_array_equal(np.load(out / "ids.npy"), ids[:6])
    for name, ix in [("hi", [1]), ("lo", [0, 2])]:
        np.testing.assert_allclose(
            np.load(out / name / "K.npy"), x[ix].T @ x[ix] / len(ix), atol=2e-6
        )
        np.testing.assert_allclose(
            np.load(out / name / "Q.npy"), z[ix].T @ z[ix] / len(ix), atol=2e-6
        )
    assert [(v["name"], v["markers"]) for v in manifest["bins"]] == [("hi", 1), ("lo", 2)]
    assert manifest["dependency_block_conflicts"] == 0
    with pytest.raises(FileExistsError):
        build_snp_grms([block], ids, pedigree(tmp_path), out)


def write_vcf(path, ids, variants, gt_only=True):
    header = (
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(ids)
        + "\n"
    )
    with path.open("w") as f:
        f.write(header)
        for bp, marker, ref, alt, genotypes in variants:
            fmt = "GT" if gt_only else "DP:GT"
            cells = genotypes if gt_only else ["2:" + s for s in genotypes]
            f.write(
                "\t".join(["1", str(bp), marker, ref, alt, ".", "PASS", ".", fmt, *cells]) + "\n"
            )


def test_separate_scaffold_refswap_origin_boundaries_and_locus_concordance(tmp_path):
    ids, g, hp, side = inputs()
    # Both markers use the same direct calls. On the first, reverse phase allele
    # coding and sample order. On the second, change one typed parental allele.
    direct = tmp_path / "direct.vcf"
    phase = tmp_path / "phase.vcf"
    unphased = ["/".join(map(str, t)) for t in hp[0]]
    phased = ["|".join(map(str, 1 - t)) for t in hp[0]]
    mismatch = phased.copy()
    mismatch[-1] = "1|1"
    # The phase scaffold compares dosages even if a mismatching parent is unphased.
    mismatch[-1] = mismatch[-1].replace("|", "/")
    phased[0] = phased[0].replace("|", "/")  # unrelated to the typed-side families
    write_vcf(direct, ids, [(10, "a", "C", "T", unphased), (20, "b", "C", "T", unphased)], False)
    write_vcf(
        phase, ids[::-1], [(10, "r1", "T", "C", phased[::-1]), (20, "r2", "T", "C", mismatch[::-1])]
    )
    origins = tmp_path / "origin"
    origins.write_text(
        "child_id\tparent_id\tchrom\tstart_bp\tend_bp\thap\n"
        + "b0\tpb\t1\t10\t21\t1\nb1\tpb\t1\t10\t21\t0\nd0\tpd\t1\t10\t21\t0\n"
    )
    out = tmp_path / "result"
    main(
        [
            "--vcf",
            str(direct),
            "--phase-vcf",
            str(phase),
            "--origins",
            str(origins),
            "--pedigree",
            str(pedigree(tmp_path)),
            "--out",
            str(out),
            "--block-size",
            "1",
        ]
    )
    entry = json.loads((out / "manifest.json").read_text())["bins"][0]
    assert entry["supported_duo_family_loci"] == 2
    p = g[0].mean() / 2
    single = [-1, 1, 0, 1, 0, -0.5]
    sib = [-1, 1, -0.5, 0.5, 0, 0]
    expected = (np.outer(single, single) + np.outer(sib, sib)) / (2 * 2 * p * (1 - p))
    np.testing.assert_allclose(np.load(out / "common/Q.npy"), expected, atol=1e-6)


def test_missing_snp_phase_and_bad_cache_cleanup(tmp_path):
    ids, g, hp, side = inputs()
    ped = pedigree(tmp_path)
    hp[0, 2] = [0, 0]
    with pytest.raises(ValueError, match="disagree"):
        build_snp_grms(
            [SNPBlock(["a"], ["1"], [10], g[:1], hp[:1], side[:1])], ids, ped, tmp_path / "bad"
        )
    assert not (tmp_path / "bad").exists()
    with pytest.raises(ValueError, match="duplicate input variant"):
        build_snp_grms(
            [SNPBlock(["dup", "dup"], ["1", "1"], [1, 2], g[:2])], ids, ped, tmp_path / "rep"
        )


def test_extended_pedigree_and_ld_annotation(tmp_path):
    p = pedigree(tmp_path)
    with p.open("a") as f:
        f.write("e\te0\ta0\ts\tw\nf\tf0\te0\tt\tx\n")
    excluded = excluded_family_pairs(p)
    assert {("a", "e"), ("a", "f"), ("e", "f")} <= set(excluded)
    assert maf_ld_groups(["a", "b", "c", "d"], [0.009, 0.001, 0.1, 0.49], [4, 1, 2, 0]) == {
        "a": "maf1_ld_high",
        "b": "maf1_ld_low",
        "c": "maf3_ld_high",
        "d": "maf3_ld_low",
    }
    with pytest.raises(ValueError, match="MAF/LD"):
        maf_ld_groups(["a"], [0.8], [1])


def test_bed_matches_direct_dosage(tmp_path):
    bed = pytest.importorskip("bed_reader")
    ids, g, _, _ = inputs()
    prefix = tmp_path / "input"
    bed.to_bed(
        str(prefix) + ".bed",
        np.where(g.T < 0, np.nan, g.T).astype("f4"),
        properties={
            "iid": ids,
            "sid": ["a", "b", "c"],
            "chromosome": ["1"] * 3,
            "bp_position": [1, 2, 3],
            "allele_1": ["A"] * 3,
            "allele_2": ["C"] * 3,
        },
        count_A1=True,
    )
    target = tmp_path / "from-bed"
    main(
        [
            "--bfile",
            str(prefix),
            "--pedigree",
            str(pedigree(tmp_path)),
            "--out",
            str(target),
            "--min-call-rate",
            ".2",
            "--block-size",
            "1",
        ]
    )
    other = tmp_path / "from-block"
    b = SNPBlock(["a", "b", "c"], ["1"] * 3, [1, 2, 3], g)
    build_snp_grms([b], ids, pedigree(tmp_path), other, min_call_rate=0.2)
    for name in ("K", "Q"):
        np.testing.assert_allclose(
            np.load(target / "common" / (name + ".npy")),
            np.load(other / "common" / (name + ".npy")),
            atol=2e-6,
        )


@pytest.mark.parametrize("gt_only", [True, False])
def test_sample_level_phase_and_vcf_filter(tmp_path, gt_only):
    ids, g, hp, _ = inputs()
    calls = ["|".join(map(str, a)) for a in hp[0]]
    for j in [0, 5]:
        calls[j] = calls[j].replace("|", "/")
    path = tmp_path / "direct.vcf"
    write_vcf(path, ids, [(10, "a", "C", "T", calls), (20, "b", "A", "C", calls)], gt_only)
    lines = path.read_text().splitlines()
    lines[-2] = lines[-2].replace("PASS", ".")
    lines[-1] = lines[-1].replace("PASS", "LowQual")
    path.write_text("\n".join(lines) + "\n")
    origin = tmp_path / "origin.tsv"
    origin.write_text(
        "child_id\tparent_id\tchrom\tstart_bp\tend_bp\thap\n"
        "b0\tpb\t1\t10\t21\t1\nb1\tpb\t1\t10\t21\t0\n"
        "d0\tpd\t1\t10\t21\t0\n"
    )
    out = tmp_path / "result"
    main(
        [
            "--vcf",
            str(path),
            "--origins",
            str(origin),
            "--pedigree",
            str(pedigree(tmp_path)),
            "--out",
            str(out),
        ]
    )
    reported = json.loads((out / "manifest.json").read_text())["bins"][0]
    assert reported["markers"] == reported["supported_duo_family_loci"] == 1
    freq = g[0].mean() / 2
    z = [-1, 1, 0, 1, 0, 0]
    np.testing.assert_allclose(
        np.load(out / "common/Q.npy"), np.outer(z, z) / (2 * freq * (1 - freq)), atol=1e-6
    )


def test_shared_callable_mask_and_map_bounds(tmp_path):
    ids, dosage, _, _ = inputs()
    variants = SNPBlock(["a", "b", "c", "d"], ["chr1"] * 4, [5, 10, 20, 30], dosage[[0, 1, 0, 0]])
    mask = tmp_path / "mask.tsv"
    mask.write_text("chrom\tstart_cm\tend_cm\n1\t1\t2\n")
    built = tmp_path / "masked"
    result = build_snp_grms(
        [variants],
        ids,
        pedigree(tmp_path),
        built,
        mask=mask,
        coordinate_map={"1": ([10, 20], [1.0, 2.0])},
    )
    assert result["bins"][0]["markers"] == 1
    assert result["qc"]["outside_mask_after_qc"] == 3
    reference = tmp_path / "expected"
    build_snp_grms([SNPBlock(["b"], ["1"], [10], dosage[1:2])], ids, pedigree(tmp_path), reference)
    for name in ["K", "Q"]:
        np.testing.assert_array_equal(
            np.load(built / "common" / (name + ".npy")),
            np.load(reference / "common" / (name + ".npy")),
        )


def test_disk_backed_reference_and_marker_ledger(tmp_path):
    ids, dosage, _, _ = inputs()
    ped = pedigree(tmp_path)
    variant_ids = ["a", "b", "c", "d", "e"]
    reference = tmp_path / "ld.tsv"
    reference.write_text(
        "variant_id\tmaf\tld_score\na\t.02\t1\nb\t.02\t3\nc\t.02\t3\nd\t.1\t4\ne\t.1\t2\n"
    )
    groups = maf_ld_groups(variant_ids, [0.02, 0.02, 0.02, 0.1, 0.1], [1, 3, 3, 4, 2])
    assigned = tmp_path / "bins.tsv"
    assigned.write_text("variant_id\tbin\n" + "".join(f"{k}\t{v}\n" for k, v in groups.items()))
    blocks = [
        SNPBlock(variant_ids[:2], ["1"] * 2, [1, 2], dosage[:2]),
        SNPBlock(variant_ids[2:], ["1"] * 3, [3, 4, 5], dosage[[0, 1, 0]]),
    ]
    opts = [{"maf_ld_file": reference}, {"bins_file": assigned}, {"variant_bins": groups}]
    expected = sorted(set(groups.values()))
    for j, opt in enumerate(opts):
        out = tmp_path / f"out{j}"
        result = build_snp_grms(blocks, ids, ped, out, **opt)
        assert [b["name"] for b in result["bins"]] == expected
        for group in expected:
            for matrix in ["K.npy", "Q.npy"]:
                np.testing.assert_array_equal(
                    np.load(out / group / matrix), np.load(tmp_path / "out0" / group / matrix)
                )
    # The duplicate crosses input blocks and its initial record fails call-rate QC.
    duplicate = SNPBlock(["a"], ["1"], [0], np.full((1, len(ids)), -1))
    with pytest.raises(ValueError, match="duplicate input variant"):
        build_snp_grms([duplicate, *blocks], ids, ped, tmp_path / "duplicate")
    assert not list(tmp_path.rglob("*.sqlite"))
