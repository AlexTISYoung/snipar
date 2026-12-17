"""Regression checks for the optional parental-origin columns of a GRDR design."""
import json
import sqlite3

import numpy as np
import pytest

from snipar.scripts.rdr import main


def write(path, header, rows):
    path.write_text("\n".join(["\t".join(header), *("\t".join(map(str, row)) for row in rows)])+"\n")


def build(path, pedigree, typed, segments, labels=None, origins=None, resolved=True, tag="design",
          policy="partial"):
    path.mkdir(exist_ok=True)
    write(path/"ped", ["family_id","child_id","mother_id","father_id","block_id"], pedigree)
    write(path/"typed", ["id"], [(s,) for s in typed])
    write(path/"segments", ["id1","hap1","id2","hap2","chrom","start_cm","end_cm"], segments)
    write(path/"mask", ["chrom","start_cm","end_cm"], [("1",0,10)])
    out = path/(tag+".sqlite")
    args = ["design","--pedigree",str(path/"ped"),"--genotyped",str(path/"typed"),
            "--segments",str(path/"segments"),"--mask",str(path/"mask"),"--out",str(out)]
    if labels is not None:
        write(path/"labels", ["child_id","chrom","start_cm","end_cm","paternal_hap"], labels)
        args += ["--origin-labels",str(path/"labels")]
    if origins is not None:
        write(path/"origins", ["child_id","parent_id","chrom","start_cm","end_cm","hap"], origins)
        args += ["--origins",str(path/"origins")]
    if resolved is not None:
        args += ["--origin-resolved" if resolved else "--no-origin-resolved"]
    args += ["--origin-policy", policy]
    main(args)
    return out


def origin_rows(path):
    with sqlite3.connect(path) as db:
        rows = db.execute("""SELECT a.id,b.id,o.q,o.r,q_pp,q_pm,q_mp,q_mm,q_u
                           FROM origin_cross_pairs o JOIN people a ON a.person=o.i
                           JOIN people b ON b.person=o.j ORDER BY a.id,b.id""")
        return {(a,b):np.array(v) for a,b,*v in rows}


# Swapping the input family order or segment endpoint order must preserve biological origin.
SIB_TRIO = [("zhome","t","tm","tf","T"),("ahome","s1","0","0","S"),("ahome","s2","0","0","S")]
TYPED = ["t","tm","tf","s1","s2"]
SEGMENTS = [("t",0,"s1",0,"1",0,10),("s2",1,"t",1,"1",0,10)]
LABELS = [(s,"1",0,10,0) for s in ("s1","s2","t")]


def test_cancellation_and_stable_orientation(tmp_path):
    result = build(tmp_path,SIB_TRIO,TYPED,SEGMENTS,LABELS)
    scores = origin_rows(result)
    assert set(scores)=={("s1","t"),("s2","t")}
    np.testing.assert_allclose(scores["s1","t"], [0,.5,.25,0,0,-.25,0])
    np.testing.assert_allclose(scores["s2","t"], [0,.5,-.25,0,0,.25,0])
    reversed_result = build(tmp_path,SIB_TRIO[::-1],TYPED,SEGMENTS[::-1],LABELS,tag="other")
    for pair,score in origin_rows(reversed_result).items():
        np.testing.assert_array_equal(score,scores[pair])
    with sqlite3.connect(result) as db:
        assert db.execute("SELECT count(*) FROM cross_pairs").fetchone()[0] == 0
        meta = json.loads(db.execute("SELECT json FROM metadata").fetchone()[0])
        assert meta["origin_cancellation_pairs"] == 2


def test_switches_partial_and_unresolved_parent_reference(tmp_path):
    # Over half of the map no biological orientation is known for t.
    # All terms involving t's father on that half must also remain unresolved.
    segments = [("s1",0,"t",0,"1",0,10),("s1",0,"tf",1,"1",0,10)]
    labels = [("s1","1",0,10,0),("s2","1",0,10,0),("t","1",0,3,0),("t","1",3,5,1)]
    result = build(tmp_path,SIB_TRIO,TYPED,segments,labels)
    scores = origin_rows(result)
    # t0 contributes +.25; its paternal reference subtracts .125.
    # PP .25*.3-.125*.5, PM .25*.2, unresolved .25*.5-.125*.5.
    np.testing.assert_allclose(scores["s1","t"], [.125,.5,.0125,.05,0,0,.0625])
    old = build(tmp_path,SIB_TRIO,TYPED,segments,labels,resolved=False,tag="pooled")
    with sqlite3.connect(result) as new, sqlite3.connect(old) as pooled:
        assert new.execute("SELECT * FROM cross_pairs").fetchall()==pooled.execute("SELECT * FROM cross_pairs").fetchall()


def test_duo_sex_from_pedigree_and_optional_direct_labels(tmp_path):
    ped = [("H2","x","0","xf","A"),("H3","y","ym","0","B")]
    typed = ["x","xf","y","ym"]
    parts = [("x",1,"y",0,"1",0,10)]
    # x paternal copy is 1. y has maternal copy 0, hence paternal copy 1.
    obs = [("x","xf","1",0,10,1),("y","ym","1",0,10,0)]
    known = build(tmp_path,ped,typed,parts,origins=obs)
    direct = build(tmp_path,ped,typed,parts,[("x","1",0,10,1),("y","1",0,10,1)],tag="explicit")
    for path in (known,direct):
        np.testing.assert_allclose(origin_rows(path)["x","y"], [.5,.5,0,.5,0,0,0])


def cache_choice(path):
    with sqlite3.connect(path) as db:
        meta = json.loads(db.execute("SELECT json FROM metadata").fetchone()[0])
        exists = db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='origin_cross_pairs'")
        choice = meta["origin_cache_policy"]
        assert choice["enabled"] == bool(exists.fetchone()) == bool(meta.get("origin_resolved"))
        return choice


def test_auto_origin_cache_after_phase_fallback(tmp_path):
    # Ten structural duo children. Children 0 and 2 are siblings.
    # Child 9 has no phase and child 8 has partial phase.
    # The unsupported child still belongs to the phenotype reference roster.
    ped = [(f"H{i}",f"c{i}",f"m{i}" if i%2 else "0","0" if i%2 else f"f{i}",f"B{i}")
           for i in range(10)]
    ped[2] = ("H0","c2","0","f0","B0")
    typed = sorted({s for row in ped for s in row[1:4] if s != "0"})
    segments = [("c0",0,"c1",1,"1",0,10), ("c0",0,"c4",0,"1",0,10)]
    origins = [(f"c{i}",f"m{i}" if i%2 else f"f{i}","1",0,5 if i==8 else 10,i%2)
               for i in range(9)]
    origins[2] = ("c2","f0","1",0,10,0)
    auto = build(tmp_path,ped,typed,segments,origins=origins,resolved=None)
    choice = cache_choice(auto)
    assert choice["request"] == "auto" and choice["enabled"]
    assert choice["effective_duo_offspring"] == 9 and choice["reference_offspring"] == 10
    assert choice["fraction"] == choice["threshold"] == .9
    np.testing.assert_allclose(origin_rows(auto)["c0","c1"], [.5,.5,0,.5,0,0,0])
    np.testing.assert_allclose(origin_rows(auto)["c0","c4"], [.5,.5,.5,0,0,0,0])
    fallback = build(tmp_path,ped,typed,segments,origins=origins,resolved=None,
                     tag="fallback",policy="fallback")
    choice = cache_choice(fallback)
    assert not choice["enabled"] and choice["effective_duo_offspring"] == 8
    assert choice["reason"] == "below_duo_threshold"
    no_phase = build(tmp_path,ped,typed,segments,resolved=None,tag="no_phase")
    assert cache_choice(no_phase)["reason"] == "no_usable_duos"


def test_auto_origin_labels_and_explicit_opt_out_preserve_pooled_scores(tmp_path):
    ped = [("H2","x","0","xf","A"),("H3","y","ym","0","B")]
    typed = ["x","xf","y","ym"]
    parts = [("x",1,"y",0,"1",0,10)]
    labels = [("x","1",0,10,1),("y","1",0,10,1)]
    auto = build(tmp_path,ped,typed,parts,labels,resolved=None)
    pooled = build(tmp_path,ped,typed,parts,labels,resolved=False,tag="disabled")
    assert cache_choice(auto)["enabled"]
    disabled = cache_choice(pooled)
    assert not disabled["enabled"] and disabled["request"] == "off"
    with sqlite3.connect(auto) as left, sqlite3.connect(pooled) as right:
        assert left.execute("SELECT * FROM cross_pairs").fetchall() == right.execute(
            "SELECT * FROM cross_pairs").fetchall()
    np.testing.assert_allclose(origin_rows(auto)["x","y"], [.5,.5,0,.5,0,0,0])


def test_contradictory_parent_copies_rejected(tmp_path):
    with pytest.raises(ValueError,match="contradictory parental-origin"):
        build(tmp_path,SIB_TRIO,TYPED,SEGMENTS,LABELS,origins=[("t","tm","1",0,10,0)])
    assert not (tmp_path/"design.sqlite").exists()


def test_unoriented_sibships_fallback_to_pool(tmp_path):
    only = [("s1",0,"t",0,"1",0,10)]
    result = build(tmp_path,SIB_TRIO,TYPED,only)
    for row in origin_rows(result).values():
        np.testing.assert_array_equal(row[2:6],0)
        assert row[-1]==row[0]


def test_all_six_classes_against_founder_vectors(tmp_path):
    """Check every origin kernel against locus-wise dot products of founder copies."""
    from itertools import combinations

    rng = np.random.default_rng(41121)
    # Two nuclear families per data type; one two-child duo has a typed father
    # and the other a typed mother. Sharing between houses is generated by
    # independent homolog labels at each grid position.
    n_loci, n_founders = 10, 6
    copies, scores, kinotypes, roster = {}, {}, {}, []
    typed, labels, homes = [], [], []
    family_type = [0,0,1,1,2,2]
    eye = np.eye(n_founders)
    for f, mode in enumerate(family_type):
        parental = rng.integers(n_founders,size=(2,2,n_loci))  # maternal, paternal
        name, mother, father = "F"+str(f), "M"+str(f), "P"+str(f)
        kids = [f"K{f}_{i}" for i in range(2)]
        homes.append(kids)
        observed = [mode==2 or (mode==1 and f%2==0), mode==2 or (mode==1 and f%2==1)]
        for parent, is_typed, homologs in zip([mother,father],observed,parental):
            if is_typed:
                typed.append(parent)
                copies[parent] = homologs
        child = np.empty((2,2,n_loci),int)
        for i,kid in enumerate(kids):
            roster.append((name,kid,mother,father,"B"+str(f)))
            typed.append(kid)
            for side in range(2):
                slots = rng.integers(2,size=n_loci)
                child[i,side] = parental[side,slots,np.arange(n_loci)]
            paternal_copy = rng.integers(2,size=n_loci)
            copies[kid] = np.where(paternal_copy,child[i],child[i,::-1])
            labels.extend((kid,"1",j,j+1,paternal_copy[j]) for j in range(n_loci))
        for i,kid in enumerate(kids):
            d = []
            for side in range(2):
                baseline = parental[side] if observed[side] else child[:,side]
                d.append(eye[child[i,side]] - eye[baseline].mean(axis=0))
            scores[kid] = d
            kinotypes[kid] = eye[child[i]].sum(axis=0)

    segments = []
    for a,b in combinations(copies,2):
        for i in range(2):
            for j in range(2):
                segments.extend((a,i,b,j,"1",k,k+1) for k in np.flatnonzero(copies[a][i]==copies[b][j]))
    out = build(tmp_path,roster,typed,segments,labels)
    rows = origin_rows(out)
    expected = set()
    for f,g in combinations(range(6),2):
        for a in homes[f]:
            for b in homes[g]:
                q = [np.sum(scores[a][i]*scores[b][j])/(2*n_loci) for i,j in [(1,1),(1,0),(0,1),(0,0)]]
                if not any(q):
                    continue
                expected.add((a,b))
                r = np.sum(kinotypes[a]*kinotypes[b])/(2*n_loci)
                np.testing.assert_allclose(rows[a,b], [sum(q),r,*q,0], atol=1e-13)
    assert set(rows)==expected
    with sqlite3.connect(out) as db:
        assert db.execute("SELECT COUNT(DISTINCT channel) FROM origin_cross_pairs").fetchone()==(6,)
