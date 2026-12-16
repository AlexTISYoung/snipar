"""Direct allele-count examples, grouped relationships and end-to-end VCF/PLINK readers."""
import csv
import gzip
import json
from pathlib import Path

import numpy as np
import pytest

from snipar.rdr_snp_matrices import (
    SNPBlock,
    FamilyRoster,
    _ld_panel,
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


def test_ld_sample_is_nested_stable_and_one_child_per_block(tmp_path):
    ids, g, hp, side = inputs()
    path = pedigree(tmp_path)
    # Two distinct nuclear families in the same connected pedigree.
    path.write_text(path.read_text().replace("\tw\ty\n", "\tw\tx\n"))
    r = FamilyRoster(ids, path)
    sample = _ld_panel(r, 100, 29)
    assert len(sample) == 3
    assert len(set(np.asarray(ids)[sample]).intersection(ids[:4])) == 1
    r2 = FamilyRoster(ids[::-1], path)
    np.testing.assert_array_equal(r.samples[sample], r2.samples[_ld_panel(r2, 3, 29)])
    with pytest.raises(ValueError, match="at least three"):
        _ld_panel(r, 2, 23)
    with pytest.raises(ValueError, match="seed"):
        _ld_panel(r, 3, -1)


def test_study_ld_default_uses_all_available_blocks_below_cap(tmp_path):
    ids, calls, haplotypes, side = inputs()
    block = SNPBlock(["a", "b", "c"], ["1"] * 3, [1, 2, 3], calls, haplotypes, side)
    m = build_snp_grms([block], ids, pedigree(tmp_path), tmp_path / "default",
                       study_ld=True, min_call_rate=.2, min_maf=0, maf_breaks=[])
    assert m["study_ld"]["requested_size"] == 20_000
    assert m["study_ld"]["sample_size"] == m["study_ld"]["blocks"] == 4
    assert m["children"] == 6 and m["samples"] == 10


def test_study_ld_full_maf_and_panel_qc(tmp_path):
    ids, g, hp, side = inputs()
    path = pedigree(tmp_path)
    r = FamilyRoster(ids, path)
    pick = _ld_panel(r, 3, 55)
    np.testing.assert_array_equal(pick, _ld_panel(r, 100, 55)[:3])
    calls = np.zeros((5, len(ids)), np.int8)
    calls[:, pick] = [[0, 1, 2], [0, 1, 2], [1, 1, 0], [0, 0, 0], [-1, 0, 1]]
    calls[3, -1] = 1  # polymorphic only in a parent
    block = SNPBlock(list("abcde"), ["1"]*5, [1,2,3,4,5], calls)
    out = tmp_path / "sample"
    kwargs = dict(min_call_rate=.8, min_maf=0)
    m = build_snp_grms([block], ids, path, out, study_ld=True, ld_sample_size=3, ld_seed=55,
                        maf_breaks=[.1], **kwargs)
    with gzip.open(out / "study_ld.tsv.gz", "rt") as f:
        table = {r["variant_id"]:r for r in csv.DictReader(f, delimiter="\t")}
    assert float(table["a"]["maf"]) == pytest.approx(3/20)
    assert float(table["d"]["maf"]) == pytest.approx(1/20)
    assert table["d"]["bin"] == "maf1_ld_low" and table["d"]["ld_score"] == "NA"
    assert table["e"]["ld_score"] == "NA" and table["e"]["ld_mac"] == "1"
    assert table["a"]["ld_mac"] == "3" and float(table["a"]["ld_score"]) == pytest.approx(2.5)
    assert m["study_ld"]["bands"]["maf1"]["unsupported"] == 2
    assert m["study_ld"]["sample_size"] == 3 and m["study_ld"]["seed"] == 55
    assert m["children"] == 6 and m["samples"] == 10
    manual = tmp_path / "manual"
    build_snp_grms([block], ids, path, manual, bins_file=out / "study_ld.tsv.gz", **kwargs)
    for b in m["bins"]:
        for k in ("K","Q"):
            np.testing.assert_array_equal(np.load(out / b[k]), np.load(manual / b[k]))
    with pytest.raises(ValueError, match="only one"):
        build_snp_grms([block], ids, path, tmp_path / "conflict", study_ld=True, family_ld=True)


def test_in_sample_ld_mixed_pedigree_and_reuse(tmp_path):
    ids, g, hp, side = inputs()
    # Two sites on one chromosome across two tiles, one unsupported marker,
    # and an independent chromosome. Keep missing family calls in the test.
    first = SNPBlock(["a"], ["1"], [10], g[:1], hp[:1], side[:1])
    second = SNPBlock(["b", "c", "d"], ["1", "1", "2"], [20, 21, 10],
                      g[[1, 2, 0]], hp[[1, 2, 0]], side[[1, 2, 0]])
    source = [first, second]
    path = tmp_path / "auto"
    kw = dict(min_call_rate=.2, min_maf=0)
    info = build_snp_grms(iter(source), ids, pedigree(tmp_path), path, family_ld=True,
                          reopen=lambda: iter(source), family_ld_radius=10, maf_breaks=[], **kw)
    with gzip.open(path / "family_ld.tsv.gz", "rt") as f:
        rows = {r["variant_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    # c_f(ab) = (-1, -1/2, 0, 0) using sibling, duo-sibling, trio, duo
    # deviations. c_f(aa) = (2,1,0,.25), c_f(bb) = (.5,.5,.25,0).
    for marker in "ab":
        assert float(rows[marker]["ld_score"]) == pytest.approx(1 + 1/np.sqrt(5.5))
        assert int(rows[marker]["informative_blocks"]) == 3
        assert rows[marker]["bin"] == "maf1_ld_low"
    assert float(rows["a"]["maf"]) == pytest.approx(.45)
    assert rows["c"]["ld_score"] == "NA"
    assert rows["c"]["informative_blocks"] == "1"
    assert rows["d"]["ld_score"] == "1.0"
    assert info["family_ld"]["bands"]["maf1"]["unsupported"] == 1
    assert info["variants_read"] == 4
    other = tmp_path / "manual"
    build_snp_grms(source, ids, pedigree(tmp_path), other,
                   bins_file=path / "family_ld.tsv.gz", **kw)
    for b in info["bins"]:
        for m in ("K", "Q"):
            np.testing.assert_array_equal(np.load(path / b[m]), np.load(other / b[m]))


def test_family_ld_mask_boundaries_and_replay(tmp_path):
    ids, g, hp, side = inputs()
    block = SNPBlock(["a", "b", "c"], ["1"] * 3, [10, 20, 30], g, hp, side)
    mask = tmp_path / "mask.tsv"
    mask.write_text("chrom\tstart_cm\tend_cm\n1\t1\t2\n")
    opts = dict(family_ld=True, mask=mask, coordinate_map={"1": ([10, 30], [0., 2.])})
    path = tmp_path / "masked"
    info = build_snp_grms([block], ids, pedigree(tmp_path), path, **opts)
    assert info["qc"]["outside_mask_after_qc"] == 1
    assert info["qc"]["failed_call_rate_or_maf"] == 1
    with gzip.open(path / "family_ld.tsv.gz", "rt") as f:
        row, = csv.DictReader(f, delimiter="\t")
    assert row["variant_id"] == "b" and float(row["ld_score"]) == 1
    with pytest.raises(ValueError, match="reopen"):
        build_snp_grms(iter([block]), ids, pedigree(tmp_path), tmp_path / "once", **opts)
    with pytest.raises(ValueError, match="marker count changed"):
        build_snp_grms([block], ids, pedigree(tmp_path), tmp_path / "lost", reopen=lambda: [], **opts)
    with pytest.raises(ValueError, match="only one"):
        build_snp_grms([block], ids, pedigree(tmp_path), tmp_path / "both", bins_file="bins", **opts)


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


def test_fixed_reference_and_batched_rare_outer_products(tmp_path):
    ids,g,hp,side=inputs()
    ped=pedigree(tmp_path)
    markers=["a","b","c"]
    ref=tmp_path/"ref.tsv"
    ref.write_text("variant_id\tmaf\tld_score\na\t0.012\t1\nb\t0.3\t1\nc\t0.25\t1\n")
    block=SNPBlock(markers,["1"]*3,[10,20,30],g,hp,side)
    options=dict(reference_weights=True,maf_ld_file=ref,maf_breaks=(.001,),min_call_rate=.2)
    out=tmp_path/"fixed"
    run=build_snp_grms([block],ids,ped,out,**options)
    assert run["marker_weight_source"]=="reference"
    assert run["families_by_typed_parents"]==[1,2,1]
    assert run["bins"][0]["possible_duo_family_loci"]==6
    p=np.where(g>=0,g,0).sum(axis=1)/(2*(g>=0).sum(axis=1))
    f=np.array([.012,.3,.25])
    s=np.sqrt(2*f*(1-f))[:,None]
    x=np.where(g[:,:6]>=0,g[:,:6]-2*p[:,None],0)/s
    z=np.array([[-1,1,0,1,0,-.5],[.5,-.5,.5,-.5,-.5,0],[0,0,-.5,.5,0,0]])/s
    for name,v in [("K",x),("Q",z)]:
        mat=np.load(out/"maf2_ld_low"/(name+".npy"))
        np.testing.assert_allclose(mat,v.T@v/3,atol=2.e-6)
    small=[SNPBlock([name],["1"],[(i+1)*10],g[i:i+1],hp[i:i+1],side[i:i+1])
           for i,name in enumerate(markers)]
    run=build_snp_grms(small,ids,ped,tmp_path/"buffered",**options,sparse_updates=True,buffer_mib=1)
    for name,v in [("K",x),("Q",z)]:
        mat=np.load(tmp_path/"buffered/maf2_ld_low"/(name+".npy"))
        np.testing.assert_allclose(mat,v.T@v/3,atol=3.e-6)
        assert run["bins"][0]["updates"][name]["blas_updates"]<=1
    with pytest.raises(ValueError,match="--maf-ld"):
        build_snp_grms([block],ids,ped,tmp_path/"bad",reference_weights=True)
    ref.write_text(ref.read_text().replace("0.012","0"))
    with pytest.raises(ValueError,match="Nonpositive"):
        build_snp_grms([block],ids,ped,tmp_path/"zero",**options)


@pytest.mark.parametrize("n",[61,529])
def test_sparse_update_corrections_and_buffer_wrap(n):
    """Alt-major and alt-minor alleles, mixed dense rows, fractional and missing dosages."""
    from snipar.rdr_snp_build import Accumulator
    rng=np.random.default_rng(448)
    baseline=rng.uniform(-.35,.35,42).astype(np.float32)
    v=np.repeat(baseline[:,None], n, axis=1)
    for i in range(len(v)):
        ii=rng.choice(n, i%4 if i%2==0 else n//3,replace=False)
        v[i,ii]+=rng.normal(size=len(ii))
    buf=Accumulator(n,1,8*n*4,True)
    assert buf.rows==4
    cache=np.zeros((n,n),np.float32,order="F")
    for i in range(0,len(v),9):
        buf.add("a",cache,v[i:i+9],baseline[i:i+9])
    stats=buf.finish("a",cache)
    assert stats["sparse_markers"]==21 and stats["blas_updates"]==6
    np.testing.assert_allclose(np.tril(cache),np.tril(v.astype(float).T@v),atol=4.e-6)


def test_heterozygosity_switch_uses_observed_children_at_prespecified_sites(tmp_path):
    ids,g,hp,side=inputs()
    markers=["a","b","c"]
    # First marker belongs to the unphased contrast even in families with
    # accurate transmissions, avoiding selection on callability within a SNP.
    b=SNPBlock(markers,["1"]*3,[1,2,3],g,hp,side,
               ref=["A","C","G"],alt=["C","T","A"])
    ref=tmp_path/"ref.tsv"
    ref.write_text("variant_id\ta1\ta2\ta1_freq\n"
                   "a\tA\tC\t0.995\nb\tT\tC\t0.4\nc\tA\tG\t0.5\n")
    out=tmp_path/"contrast"
    cfg=dict(frequency_file=ref,min_call_rate=.2,duo_het_below=.01,reference_weights=True)
    manifest=build_snp_grms([b],ids,pedigree(tmp_path),out,**cfg)
    z=np.array([[-1.,1.,-.5,.5,0.,.495],
                [.5,-.5,.5,-.5,-.5,.5],[0.,0.,-.5,.5,0.,0.]])
    # At b, parent pd=2 in the original example. The phased transmission
    # is 1, giving zero deviation in that singleton.
    z[1,5]=0.
    p=np.array([.005,.4,.5])
    z/=np.sqrt(2*p*(1-p))[:,None]
    observed=np.load(out/"common"/"Q.npy")
    np.testing.assert_allclose(observed,z.T@z/3,rtol=2.e-6,atol=2.e-6)
    stats=manifest["bins"][0]
    assert stats["heterozygosity"]==dict(markers=1,eligible_heterozygous_parent_loci=2,
                                           nonzero_heterozygosity_corrections=1)
    assert stats["supported_duo_family_loci"]==1
    # Ref/alt reversal changes the sign of every children's deviation at a,
    # leaving Q unchanged.
    rev=g.copy()
    rev[0]=2-rev[0]
    hp2=hp.copy()
    hp2[0]=1-hp2[0]
    c=SNPBlock(markers,["1"]*3,[1,2,3],rev,hp2,side,
               ref=["C","C","G"],alt=["A","T","A"])
    build_snp_grms([c],ids,pedigree(tmp_path),tmp_path/"reverse",**cfg)
    np.testing.assert_allclose(np.load(tmp_path/"reverse/common/Q.npy"),observed,atol=1.e-6)


def test_unphased_with_combined_reference_and_arbitrary_other_allele(tmp_path):
    from snipar.rdr_snp_duo import heterozygosity_adjustment
    # Full enumeration fixes the other parent's transmission separately in
    # each comparison. A preassigned external weight may be misspecified.
    k=np.ones(2,int)
    for p in (.0001,.25,.5,.8):
        for a in (0,1):
            child=np.array([[a,a+1]])
            h,n=heterozygosity_adjustment(child,np.ones_like(child),[0,1],k,[p])
            assert n==2
            assert h.sum()==0.
            assert np.mean(h*child)==pytest.approx(.25*(1-2*p)*(1-2*a))
    ids,g,_,_=inputs()
    ref=tmp_path/"ref.tsv"
    ref.write_text("variant_id\tmaf\tld_score\ta1\ta2\ta1_freq\n"
                   "a\t0.005\t1\tC\tA\t0.005\nb\t0.005\t2\tT\tC\t0.005\n")
    block=SNPBlock(["a","b"],["1"]*2,[1,2],g[:2],ref=["A","C"],alt=["C","T"])
    opts=dict(maf_ld_file=ref,reference_weights=True,duo_het_below=.01)
    out=tmp_path/"g"
    manifest=build_snp_grms([block],ids,pedigree(tmp_path),out,**opts)
    assert len(manifest["bins"])==2
    assert all(b["supported_duo_family_loci"]==0 for b in manifest["bins"])
    # A 0/1 unphased child of a heterozygote is informative.
    assert np.load(out/"maf1_ld_low"/"Q.npy")[5,5]==pytest.approx(.495**2/(2*.005*.995))
    # The second marker has a homozygous parent in the singleton duo.
    assert np.load(out/"maf1_ld_high"/"Q.npy")[5,5]==0.


@pytest.mark.parametrize("columns,line,reason",[
    ("","","a1"),
    ("\ta1\ta2\ta1_freq","\tC\tG\t0.2","alleles disagree"),
    ("\ta1\ta2\ta1_freq","\tC\tA\t0.499","maf and a1_freq"),
    ("\ta1\ta2\ta1_freq","\tA\tA\t0.2","distinct"),
])
def test_oriented_frequency_guardrails(tmp_path,columns,line,reason):
    ids,g,_,_=inputs()
    ref=tmp_path/"ref"
    ref.write_text("variant_id\tmaf\tld_score"+columns+"\na\t.2\t4"+line+"\n")
    block=SNPBlock(["a"],["1"],[1],g[:1],ref=["A"],alt=["C"])
    with pytest.raises(ValueError,match=reason):
        build_snp_grms([block],ids,pedigree(tmp_path),tmp_path/"out",
                       maf_ld_file=ref,duo_het_below=.25)
