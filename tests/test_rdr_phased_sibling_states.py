"""Regression checks for combining native sibling states with phased haplotype tracts."""
import sqlite3
from types import SimpleNamespace

import pytest

from snipar import rdr
from snipar.rdr_reml_grm import build, load, validate_sibling_source


def table(path, columns, rows):
    with path.open("w") as f:
        print(*columns.split(), sep="\t", file=f)
        for row in rows:
            print(*row, sep="\t", file=f)
    return path


def inputs(tmp, *, with_siblings=True):
    fam = [("f","a","x","y","z"), ("f","b","x","y","z"), ("f","c","x","y","z")]
    fam += [("g","d","a","u","z"), ("h","e","b","v","z")]
    if not with_siblings:
        fam = fam[-2:]
    gen = table(tmp/"gen","id",[(s,) for s in "abcdeuv"])
    pedigree = table(tmp/"ped","family_id child_id mother_id father_id block_id", fam)
    seg = table(tmp/"seg","id1 hap1 id2 hap2 chrom start_cm end_cm",[
        ("a",0,"b",0,"1",0,10), ("a",1,"b",0,"1",1,3), ("a",0,"b",1,"1",2,4),
        ("b",1,"a",1,"1",2,3), ("b",1,"a",1,"1",2,3), ("b",0,"c",1,"1",6,10),
        ("d",0,"e",0,"2",0,2)])
    mask = table(tmp/"mask","chrom start_cm end_cm",[("1",0,4),("1",6,10),("2",0,2)])
    hbd = table(tmp/"hbd","id chrom start_cm end_cm",[("a",1,1,3),("b",1,2,4)])
    rows = []
    if with_siblings:
        rows = [("b","a",1,0,5,2),("a","b",1,5,10,1),("a","b",2,0,2,0),
                ("a","c",1,0,10,0),("a","c",2,0,2,1),
                ("b","c",1,0,10,0),("b","c",2,0,2,0)]
    state = table(tmp/"states","id1 id2 chrom start_cm end_cm state",reversed(rows))
    return SimpleNamespace(pedigree=pedigree, genotyped=gen, segments=seg, mask=mask, hbd=hbd,
                           origins=None, origin_policy="partial", out=tmp/"design", tmpdir=tmp,
                           sibling_states=state)


def test_design_and_grm_use_identical_integrated_states(tmp_path):
    args = inputs(tmp_path)
    qc = rdr.build_design(args)
    assert qc["sib_pairs"] == 3
    assert qc["sibling_pair_cm"] == 30
    # AB has 3 cM of HBD (1 cM in both), AC and BC each have 2 cM.
    assert qc["sibling_hbd_pair_cm"] == 7
    assert qc["sibling_native_pair_cm"] == 23
    assert qc["sibling_pairs_with_hbd"] == 3
    def query(con):
        return con.execute("SELECT * FROM cross_pairs ORDER BY i,j,channel").fetchall()
    with sqlite3.connect(args.out) as db:
        mixed_cross = query(db)
        vals = {(a,b):(r,rs,ok) for a,b,r,rs,ok in db.execute("""
            SELECT a.id,b.id,s.r,s.r_self,s.coherent FROM sib_pairs s
            JOIN people a ON s.i=a.person JOIN people b ON s.j=b.person""")}
        assert vals[("a","b")] == pytest.approx((.7,.5,1))
        assert vals[("a","c")][0] == pytest.approx(.1)
        assert vals[("b","c")][0] == 0
        r, = db.execute("""SELECT k.r FROM trio_kin k JOIN trio_members a ON a.k=k.i
                            JOIN trio_members b ON b.k=k.j WHERE a.id='a' AND b.id='b'""").fetchone()
        assert r == pytest.approx(.7)  # a and b are parents in separate complete trios
    args_legacy = SimpleNamespace(**{**vars(args),"sibling_states":None,"out":tmp_path/"legacy"})
    rdr.build_design(args_legacy)
    with sqlite3.connect(args_legacy.out) as db:
        assert mixed_cross and mixed_cross == query(db)
    out = tmp_path/"kin.npz"
    build(args.genotyped,args.segments,args.mask,args.hbd,out,sibling_design=args.out)
    validate_sibling_source(out,None,qc)
    with pytest.raises(ValueError,match="different sibling IBD sources"):
        validate_sibling_source(out,None,{"sibling_ibd_signature":"other"})
    k, ids = load(out)
    ix = {s:i for i,s in enumerate(ids)}
    for (a,b),(r,_,_) in vals.items():
        assert k[ix[a],ix[b]] == k[ix[b],ix[a]] == r
    assert k[ix["d"],ix["e"]] == pytest.approx(.1)
    assert k[ix["a"],ix["a"]] == pytest.approx(1.2)
    # Same total HBD length but a different location changes the hybrid rules.
    args.hbd.write_text(args.hbd.read_text().replace("a\t1\t1\t3","a\t1\t0\t2"))
    with pytest.raises(ValueError,match="same HBD tracts"):
        build(args.genotyped,args.segments,args.mask,args.hbd,tmp_path/"bad.npz",sibling_design=args.out)
    assert not (tmp_path/"bad.npz").exists()


@pytest.mark.parametrize("old,new,error",[
    ("a\tb\t1\t5\t10\t1","a\tb\t1\t7\t10\t1","Gap"),
    ("a\tb\t1\t5\t10\t1","a\tb\t1\t4\t10\t1","Overlapping"),
    ("a\tb\t2\t0\t2\t0\n","","Missing chromosome"),
    ("b\tc\t1\t0\t10\t0\n","","Missing chromosome"),
    ("a\tc\t1\t0\t10\t0","a\td\t1\t0\t10\t0","Unverified"),
    ("a\tc\t1\t0\t10\t0","a\tc\t1\t0\t10\t3","Invalid chromosome or sibling IBD state"),
])
def test_incomplete_or_overlapping_tracks_rejected(tmp_path,old,new,error):
    args = inputs(tmp_path)
    args.sibling_states.write_text(args.sibling_states.read_text().replace(old,new))
    with pytest.raises(ValueError,match=error):
        rdr.build_design(args)
    assert not args.out.exists()


def test_empty_eligible_sibling_set(tmp_path):
    args = inputs(tmp_path,with_siblings=False)
    qc = rdr.build_design(args)
    assert qc["sib_pairs"] == qc["sibling_pair_cm"] == 0
    build(args.genotyped,args.segments,args.mask,args.hbd,tmp_path/"kin.npz",sibling_design=args.out)
    validate_sibling_source(tmp_path/"kin.npz",None,qc)


def test_grm_roster_includes_parent_only_samples(tmp_path):
    args = inputs(tmp_path)
    rdr.build_design(args)
    # u is a genotyped parent of d, with no row in the design's offspring table.
    args.genotyped.write_text(args.genotyped.read_text().replace("u\n",""))
    with pytest.raises(ValueError, match="same genotyped roster"):
        build(args.genotyped,args.segments,args.mask,args.hbd,tmp_path/"partial.npz",
              sibling_design=args.out)
    assert not (tmp_path/"partial.npz").exists()

def test_offspring_stream_keeps_parents_who_are_also_children(tmp_path):
    args = inputs(tmp_path)
    with args.segments.open("a") as f:
        f.write("u\t0\tv\t0\t1\t0\t3\n")
    with args.hbd.open("a") as f:
        f.write("u\t1\t0\t2\n")
    meta = rdr.build_design(args)
    common = (args.genotyped, args.segments, args.mask, args.hbd)
    with pytest.raises(ValueError,match="sibling-design"):
        build(*common,tmp_path/"no_design.npz",offspring_only=True)
    full = tmp_path/"full.npz"
    build(*common,full,sibling_design=args.out,offspring_only=False,grm_buffer_mib=0)
    old, keys = load(full,require_parents=True)
    for restrict in (True,False):
        file = tmp_path/f"stream{restrict}.npz"
        build(*common,file,sibling_design=args.out,offspring_only=restrict,grm_buffer_mib=1)
        validate_sibling_source(file,None,meta)
        k, names = load(file)
        assert "".join(names) == ("abcde" if restrict else "abcdeuv")
        ii = [list(keys).index(who) for who in names]
        assert (k!=old[ii,:][:,ii]).nnz == 0
    # The provenance check still covers parents who are not in the reduced GRM.
    args.segments.write_text(args.segments.read_text().replace("v\t0\t1\t0\t3","v\t0\t1\t0\t2"))
    with pytest.raises(ValueError,match="same haplotype"):
        build(*common,tmp_path/"reject.npz",sibling_design=args.out,
              offspring_only=True,grm_buffer_mib=1)
