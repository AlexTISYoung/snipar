"""Transmission recovery, including parental-origin and direction checks."""
from itertools import combinations, product
from types import SimpleNamespace
import sqlite3
import csv
import json
import numpy as np
import pytest
from snipar import rdr, rdr_ibd as ibd, rdr_mask
from snipar.rdr_copies import reference, schedules
from snipar.rdr_snp_matrices import SNPBlock, build_snp_grms
from snipar.scripts.rdr import main


def test_recover_all_states():
    for k in range(2, 7):
        for pattern in product(range(4), repeat=k):
            x = np.array(pattern)
            alleles = np.column_stack([x % 2, x // 2])
            state = {(i, j): int(sum(alleles[i] == alleles[j])) for i, j in combinations(range(k), 2)}
            b, w = reference(k, state)
            np.testing.assert_allclose(np.array(w) @ alleles, [np.unique(a).mean() for a in alleles.T])
            assert b == min(state.values())
            if k == 2:
                assert w == (0.5, 0.5)
    assert reference(3, {(0, 1): 1, (1, 2): 1, (0, 2): 1}) is None


def write(path, header, rows):
    with path.open("w", newline="") as file:
        w = csv.writer(file, delimiter="\t")
        w.writerow(header.split())
        w.writerows(rows)
    return path


def prepare(p, phase=True, parents=False):
    ids = []
    ped = []
    states = []
    geno = {}
    origin = []
    for f, n in zip(("a", "b", "c"), (0, 1, 2)):
        mom, dad = f + "m", f + "p"
        if parents:
            n = 2
        # Children 0,1,2 inherit 00,00,11 from the same four
        # founder copies. Typed mother uses a half-allele reference.
        geno[mom] = [0, 1]
        geno[dad] = [2, 3]
        ids.extend([mom, dad][:n])
        for i, v in enumerate((0, 0, 1)):
            kid = f + str(i)
            geno[kid] = [v, 2 + v]
            ids.append(kid)
            ped.append([f, kid, mom, dad, f])
            if phase:
                origin.append([kid, mom, 1, 0, 1, 0])
        for i, j in combinations(range(3), 2):
            states.append([f + str(i), f + str(j), 1, 0, 1, 2 if j == 1 else 0])
    seg = []
    for a, b in combinations(ids, 2):
        for h, j in product(range(2), repeat=2):
            if geno[a][h] == geno[b][j]:
                seg.append([b, j, a, h, 1, 0, 1])
    args = SimpleNamespace(
        pedigree=write(p / "ped", "family_id child_id mother_id father_id block_id", ped[::-1]),
        genotyped=write(p / "gen", "id", [[x] for x in ids]),
        mask=write(p / "mask", "chrom start_cm end_cm", [[1, 0, 1]]),
        origins=write(p / "orig", "child_id parent_id chrom start_cm end_cm hap", origin),
        sibling_states=write(p / "states", "id1 id2 chrom start_cm end_cm state", states[::-1]),
        hbd=write(p / "hbd", "id chrom start_cm end_cm", []),
        segments=write(p / "segments", "id1 hap1 id2 hap2 chrom start_cm end_cm", seg),
        origin_policy="partial",
        tmpdir=None,
        out=p / "design",
        copy_reference=True,
        focal_only=True,
        mode="mixed",
        min_children=2,
        seed=4021,
    )
    return args, ids, geno


def test_schedule(tmp_path):
    a, ids, geno = prepare(tmp_path)
    f = {"a": ["a2", "a1", "a0"], "b": ["b2", "b1", "b0"], "c": ["c2", "c1", "c0"]}
    auto = write(a.hbd, "id chrom start_cm end_cm", [["a0", "1", 0.25, 0.75]])
    mask = ibd.mask_and_origins(a.mask, None)[0]
    sched, qc = schedules(a.sibling_states, f, mask, auto)
    assert qc["changed_family_cm"] == 2.5 and qc["hbd_family_cm"] == 0.5
    assert len(sched["a"]["1"].ranges) == 2
    assert sched["a"]["1"].value(0.1) == (0.5, 0.0, 0.5)
    with pytest.raises(ValueError, match="missing interval"):
        sched["a"]["1"].value(0.5)
    with a.sibling_states.open("a") as h:
        h.write("a1\ta0\t1\t0\t0.05\t0\n")
    with pytest.raises(ValueError, match="Overlapping"):
        schedules(a.sibling_states, f, mask, auto)


def test_segment_design_and_sibling_states(tmp_path):
    args, ids, geno = prepare(tmp_path)
    rdr.build_design(args)
    with sqlite3.connect(args.out) as con:
        meta = json.loads(con.execute("SELECT json FROM metadata").fetchone()[0])
        assert meta["copy_reference"]["families_changed"] == 2
        q = list(
            con.execute(
                "SELECT u.id,v.id,q,r FROM cross_pairs x JOIN people u ON x.i=u.person JOIN people v ON x.j=v.person"
            )
        )
        assert len(q) == 27
        for x, y, s, r in q:
            same = geno[x] == geno[y]
            assert s == (0.5 if same else -0.5)
            assert r == int(same)
    # The default retains ordinary weighting for untyped parents.
    args.copy_reference = False
    args.out = tmp_path / "ordinary"
    rdr.build_design(args)
    with sqlite3.connect(args.out) as con:
        v = np.array(list(con.execute("SELECT q FROM cross_pairs"))).ravel()
        assert np.any(np.abs(v) < 0.4)


@pytest.mark.parametrize("phased", [True, False])
def test_markers_match_copy_vectors(tmp_path, phased):
    args, ids, geno = prepare(tmp_path)
    # SNP 1 distinguishes the copies on the second side. SNP 2 is
    # on the first side. Test the fourth marker at an uncovered boundary.
    H = np.stack([np.array([[int(u == a) for u in geno[k]] for k in ids]) for a in (3, 1, 2, 0)])
    index = np.full(H.shape[:2], 0)
    index[0, :] = -1
    block = SNPBlock(
        ["one", "two", "three", "four"],
        ["1"] * 4,
        [1, 2, 3, 4],
        H.sum(2),
        H if phased else None,
        index if phased else None,
        cm=[0, 0.1, 0.99, 1.0],
    )
    root = tmp_path / "snp"
    m = build_snp_grms(
        [block],
        ids,
        args.pedigree,
        root,
        mask=args.mask,
        copy_reference=True,
        sibling_states=args.sibling_states,
        hbd=args.hbd,
    )
    assert m["copy_reference"]["marker_family_references"] == 6
    item = m["bins"][0]
    q = np.load(root / item["Q"])
    k = np.load(root / item["K"])
    p = H[:3].sum(2).mean(axis=1) / 2
    z = np.tile(np.array([-0.5, -0.5, 0.5]), 3)
    expected = np.outer(z, z) * np.mean(1 / (2 * p * (1 - p)))
    np.testing.assert_allclose(q, expected, atol=2.0e-6)
    other = tmp_path / "default"
    m = build_snp_grms([block], ids, args.pedigree, other, mask=args.mask)
    np.testing.assert_array_equal(k, np.load(other / m["bins"][0]["K"]))
    assert not np.allclose(q, np.load(other / m["bins"][0]["Q"]))


def test_available_one_side_only(tmp_path):
    a, ids, geno = prepare(tmp_path)
    state = write(
        a.sibling_states,
        "id1 id2 chrom start_cm end_cm state",
        [
            [f + str(i), f + str(j), 1, 0, 1, 2 if j == 1 else 1]
            for f in ("a", "b")
            for i, j in combinations(range(3), 2)
        ],
    )
    # On the first variant the single typed mother's homolog always
    # transmits the minor allele. The paternal side reveals both copies.
    H = np.zeros((1, len(ids), 2), int)
    for x in ("a", "b"):
        for c in range(3):
            H[0, ids.index(x + str(c))] = [1, int(c == 2)]
    H[0, ids.index("bm")] = [0, 1]
    block = SNPBlock(["u"], ["1"], [1], H.sum(2), H, np.zeros(H.shape[:2]), cm=[0.2])
    m = build_snp_grms(
        [block], ids, a.pedigree, tmp_path / "out", mask=a.mask, copy_reference=True, sibling_states=state
    )
    q = np.load(tmp_path / "out" / m["bins"][0]["Q"])
    p = H.mean()
    z = np.r_[[-0.5, -0.5, 0.5], [0, 0, 1.0], [0, 0, 0]]
    np.testing.assert_allclose(q, np.outer(z, z) / (2 * p * (1 - p)), atol=3.0e-7)


def test_holdout_outputs_separate_directions(tmp_path):
    a, ids, geno = prepare(tmp_path, parents=True)
    a.mode = "sib"
    rows, roles = rdr_mask.run(a)
    r = next(x for x in rows if x["component"] == "sib_sib")
    assert r["informative_pairs"] == 3
    assert r["child1_parent2_ratio"] + r["child2_parent1_ratio"] == r["child_midparent_slope"]
    assert abs(r["full_response"] - 1) < 1.0e-12
    assert (tmp_path / "design.copies.json").exists()
    assert all(x["used"] == "sib" for x in roles)
