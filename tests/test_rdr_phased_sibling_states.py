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


def _posterior_for_mask(path,chrom):
    import numpy as np
    import h5py

    with h5py.File(path,"w") as h:
        h.attrs["chromosome"]=f"chr{chrom}"
        h["pairs"]=np.array([["a","b"],["c","a"],["b","c"]],dtype="S")
        h["genetic_map_cm"]=[0.,2.,6.,10.]
        hbd=h.create_group("hbd")
        hbd.attrs["version"]=1
        moments=np.repeat(np.array([[.12,.04,.5],[.08,.12,.3],[.04,.08,.9]])[:,None,:],4,axis=1)
        if chrom==1:
            moments[0,:,2]=[0.,1.,.2,.3]
        hbd["sharing"]=moments
        hbd["sharing"].attrs["columns"]="F1 F2 R"


def test_native_posterior_replaces_both_f_and_r_in_all_caches(tmp_path):
    from snipar.rdr_sibling_hbd import summarize, marker_weights
    from snipar.rdr_ibd import mask_and_origins
    import numpy as np

    args=inputs(tmp_path)
    for ch in (1,2):
        _posterior_for_mask(tmp_path/f"sib{ch}",ch)
    masks=mask_and_origins(args.mask,None)[0]
    # Midpoints at 1,4,8. Drop the 4-6 gap in the first chromosome.
    np.testing.assert_allclose(marker_weights([0.,2.,6.,10.],masks["1"]),[1/8,3/8,2/8,2/8])
    assert summarize(tmp_path/"sib@",args.mask,tmp_path/"summary.tsv.gz")==6
    args.sibling_states=tmp_path/"summary.tsv.gz"
    args.hbd.write_text(args.hbd.read_text()+"d\t1\t6\t7\n")
    missing=SimpleNamespace(**dict(vars(args),hbd=None))
    with pytest.raises(ValueError,match="without a sibling"):
        rdr.build_design(missing)
    qc=rdr.build_design(args)
    assert qc["sibling_hbd_people"]==3
    assert qc["sibling_ibd_source"]=="snipar_hbd"
    with sqlite3.connect(args.out) as con:
        assert dict(con.execute("SELECT id,f FROM trio_members"))==pytest.approx(
            dict(a=.12,b=.04,d=.1,e=0,u=0,v=0))
        assert con.execute("SELECT r, r_self FROM sib_pairs WHERE i=0 AND j=1").fetchone()==pytest.approx((.5,.42))
        assert con.execute("SELECT r FROM trio_kin k JOIN trio_members x ON x.k=k.i "
                           "JOIN trio_members y ON y.k=k.j WHERE x.id='a' AND y.id='b'").fetchone()==pytest.approx((.5,))
    for full in (True,False):
        out=tmp_path/f"kin{full}.npz"
        build(args.genotyped,args.segments,args.mask,args.hbd,out,sibling_design=args.out,offspring_only=not full)
        validate_sibling_source(out,None,qc)
        k,ids=load(out)
        wanted=dict(a=.12,b=.04,c=.08,d=.1,e=0,u=0,v=0)
        np.testing.assert_allclose(k.diagonal(),[1+wanted[v] for v in ids])
        assert k[0,1]==pytest.approx(.5)
        assert k[3,4]==pytest.approx(.1)
    args.mask.write_text(args.mask.read_text().replace("1\t6\t10","1\t5\t9"))
    args.out=tmp_path/"bad"
    with pytest.raises(ValueError,match="same mask"):
        rdr.build_design(args)
    assert not args.out.exists()


def test_native_pure_siblings_need_no_external_hbd(tmp_path):
    from snipar.rdr_sibling_hbd import summarize
    import h5py

    args=inputs(tmp_path)
    for ch in (1,2):
        _posterior_for_mask(tmp_path/f"sib{ch}",ch)
    args.genotyped=table(tmp_path/"gen","id",[(x,) for x in "abc"])
    args.pedigree.write_text("\n".join(args.pedigree.read_text().splitlines()[:4])+"\n")
    args.hbd=None
    args.segments.write_text(args.segments.read_text().splitlines()[0]+"\n")
    args.sibling_states=tmp_path/"moments"
    with pytest.raises(ValueError,match="every chromosome"):
        summarize([tmp_path/"sib1"],args.mask,args.sibling_states)
    summarize([tmp_path/"sib1",tmp_path/"sib2"],args.mask,args.sibling_states)
    qc=rdr.build_design(args)
    out=tmp_path/"kin.npz"
    build(args.genotyped,args.segments,args.mask,None,out,sibling_design=args.out)
    validate_sibling_source(out,None,qc)
    assert load(out)[0][0,0]==pytest.approx(1.12)
    rows=args.sibling_states.read_text().splitlines()
    args.out=tmp_path/"bad"
    for changes,error in ((rows[:-1],"Missing"),(rows+rows[-1:],"Duplicate")):
        args.sibling_states.write_text("\n".join(changes)+"\n")
        with pytest.raises(ValueError,match=error):
            rdr.build_design(args)
    with h5py.File(tmp_path/"sib2","r+") as h:
        del h["hbd"]
    with pytest.raises(ValueError,match="--hbd --posterior"):
        summarize(tmp_path/"sib@",args.mask,tmp_path/"not_hbd")


def test_batched_hbd_summary_requires_exactly_one_row_per_pair_and_chromosome(tmp_path):
    from snipar.rdr_sibling_hbd import summarize
    import h5py

    args=inputs(tmp_path)
    for ch in (1,2):
        for batch,keep in enumerate((slice(None,1),slice(1,None))):
            path=tmp_path/f"batch{batch}_{ch}"
            _posterior_for_mask(path,ch)
            with h5py.File(path,"r+") as h:
                for key in ("pairs","hbd/sharing"):
                    x=h[key][keep]
                    del h[key]
                    h[key]=x
                h["hbd/sharing"].attrs["columns"]="F1 F2 R"
    batches=[tmp_path/"batch0_@",tmp_path/"batch1_@"]
    assert summarize(batches,args.mask,tmp_path/"all")==6
    with pytest.raises(ValueError,match="every chromosome"):
        summarize([batches[0],tmp_path/"batch1_2"],args.mask,tmp_path/"missing")
    with pytest.raises(ValueError,match="duplicate"):
        summarize(batches+batches,args.mask,tmp_path/"duplicated")


@pytest.mark.parametrize("f1, r, expected", [(0., .5, .5), (1., 0., -.5)])
def test_zero_physical_sharing_does_not_identify_sibling_distance(tmp_path, f1, r, expected):
    """AB x AC, children AC/BA or AA/BC. Both have physical IBD0."""
    import numpy as np
    import h5py
    from snipar.rdr_sibling_hbd import summarize

    args = inputs(tmp_path)
    args.genotyped = table(tmp_path/"gen", "id", [("a",), ("b",)])
    args.pedigree = table(tmp_path/"ped", "family_id child_id mother_id father_id block_id",
                          [("f", k, "m", "p", "f") for k in "ab"])
    args.mask = table(tmp_path/"mask", "chrom start_cm end_cm", [(1, 0, 10)])
    args.hbd = None
    args.segments = table(tmp_path/"seg", "id1 hap1 id2 hap2 chrom start_cm end_cm", [])
    args.sibling_states = tmp_path/"joint"
    with h5py.File(tmp_path/"states.h5", "w") as h:
        h.attrs["chromosome"] = "1"
        h["pairs"] = np.asarray([["a", "b"]], dtype="S")
        h["genetic_map_cm"] = [0., 10.]
        group = h.create_group("hbd")
        group.attrs["version"] = 1
        group["sharing"] = np.array([[[f1, 0., r]]*2])
        group["sharing"].attrs["columns"] = "F1 F2 R"
    summarize(tmp_path/"states.h5", args.mask, args.sibling_states)
    rdr.build_design(args)
    with sqlite3.connect(args.out) as db:
        relation, difference = db.execute("SELECT r, r_self FROM sib_pairs").fetchone()
    assert (relation, difference) == pytest.approx((r, expected))
    kfile = tmp_path/"matrix.npz"
    build(args.genotyped, args.segments, args.mask, None, kfile, sibling_design=args.out)
    kin, ids = load(kfile)
    assert list(ids) == ["a", "b"]
    np.testing.assert_allclose(kin.toarray(), [[1 + f1, r], [r, 1]])
    z = np.array([1., -1.]) / np.sqrt(2)
    assert z @ kin @ z == pytest.approx(1 - expected)


def test_hbd_posterior_respects_copy_matching_bound(tmp_path):
    import h5py
    from snipar.rdr_sibling_hbd import summarize, validate

    # Autozygosity in just one child cannot produce more than two
    # cross-child matches. Positive semidefiniteness alone misses this.
    for f1, f2 in [(0., 1.), (1., 0.), (.05, .8)]:
        validate(f1, f2, 1. + min(f1, f2))
        with pytest.raises(ValueError, match="posterior sibling"):
            validate(f1, f2, 1.1)
    validate(1., 1., 2.)
    args = inputs(tmp_path)
    _posterior_for_mask(tmp_path/"bad.h5", 1)
    with h5py.File(tmp_path/"bad.h5", "r+") as h:
        # One impossible marker can be hidden by an otherwise valid mean.
        h["hbd/sharing"][0, 0] = [0., 1., 1.1]
    with pytest.raises(ValueError, match="marker-specific"):
        summarize(tmp_path/"bad.h5", args.mask, tmp_path/"bad")
    assert not (tmp_path/"bad").exists()
