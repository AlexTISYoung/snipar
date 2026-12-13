"""Independent map-weighted audit of a small synthetic sibling-IBD analysis."""
import csv
import gzip
import sqlite3
from collections import Counter, defaultdict

import numpy as np
from scipy import sparse


def records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def pair(row):
    return tuple(sorted((row["id1"], row["id2"])))


def union(intervals):
    spans = []
    for a, b in sorted(intervals):
        if spans and a <= spans[-1][1]:
            spans[-1] = (spans[-1][0], max(b, spans[-1][1]))
        else:
            spans.append((a, b))
    return spans


def span_intersections(intervals, mask):
    for a,b in intervals:
        for lo,hi in mask:
            if min(b, hi) > max(a, lo):
                yield max(a, lo), min(b, hi)


def check_sibling_truth(fixture, run):
    joined = run / "joined"
    mask = defaultdict(list)
    for row in records(joined / "mask.tsv"):
        mask[row["chrom"]].append((float(row["start_cm"]), float(row["end_cm"])))
    genome = sum(b-a for pieces in mask.values() for a,b in pieces)
    with np.load(run / "diploid.npz", allow_pickle=False) as z:
        matrix = sparse.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"])).toarray()
        ids = {who:i for i,who in enumerate(z["ids"].astype(str))}
    with sqlite3.connect(run / "design.sqlite") as db:
        cached = {tuple(sorted((a,b))):(r,delta2) for a,b,r,delta2 in db.execute(
            "SELECT x.id,y.id,s.r,s.ibd2 FROM sib_pairs s JOIN people x ON x.person=s.i JOIN people y ON y.person=s.j")}
    # Integrate the union of calls independently of the production system for
    # every homolog pair. Include within-person calls for the HBD diagonal.
    edges, auto = defaultdict(list), defaultdict(list)
    for row in records(joined / "segments.tsv.gz"):
        a,b = row["id1"],row["id2"]
        h,j = row["hap1"],row["hap2"]
        if b<a: a,b,h,j=b,a,j,h
        edges[a,b,row["chrom"],h,j].append((float(row["start_cm"]),float(row["end_cm"])))
    for row in records(joined / "hbd.tsv.gz"):
        auto[row["id"],row["chrom"]].append((float(row["start_cm"]),float(row["end_cm"])))
    auto = {key: list(span_intersections(union(segs),mask[key[1]])) for key,segs in auto.items()}
    hap_r = Counter()
    hbd = Counter()
    for (i,ch), spans in auto.items():
        hbd[i] += sum(b-a for a,b in spans)/genome
    corrected = Counter()
    for (i,j,ch,_,__), spans in edges.items():
        pieces = list(span_intersections(union(spans),mask[ch]))
        hap_r[i,j] += sum(b-a for a,b in pieces)/(2*genome)
        if (i,j) in cached:
            affected = union(auto.get((i,ch),[]) + auto.get((j,ch),[]))
            corrected[i,j] += sum(b-a for a,b in span_intersections(pieces,affected))/(2*genome)
    calls, coverage, r, delta2 = defaultdict(list),Counter(),Counter(),Counter()
    native = "R" in next(records(joined / "sibling_states.tsv.gz"))
    native_f, weight = Counter(), Counter()
    for row in records(joined / "sibling_states.tsv.gz"):
        key=pair(row); i,j=key; ch=row["chrom"]
        if native:
            assert key in cached and ch in mask
            span = sum(b-a for a,b in mask[ch])
            np.testing.assert_allclose(span, float(row["span_cm"]), rtol=1.e-10)
            coverage[key] += span
            r[key] += span * float(row["R"]) / genome
            for member, name in ((row["id1"], "F1"), (row["id2"], "F2")):
                native_f[member] += span * float(row[name])
                weight[member] += span
            continue
        k=int(row["state"])
        assert key in cached and k in (0,1,2)
        pieces = list(span_intersections([(float(row["start_cm"]),float(row["end_cm"]))],mask[ch]))
        hbd_region = union(auto.get((i,ch),[]) + auto.get((j,ch),[]))
        width=sum(b-a for a,b in pieces)
        affected=sum(b-a for a,b in span_intersections(pieces,hbd_region))
        coverage[key]+=width
        r[key]+=(width-affected)*k/(2*genome)
        delta2[key]+=(width-affected)*(k==2)/genome
        calls[key,ch].extend((a,b,k) for a,b in pieces)
    if native:
        # These posteriors replace the segment correction for covered pairs.
        corrected.clear()
        # Preserve hap-IBD estimates for people outside these pairs.
        for who, span in weight.items():
            hbd[who] = native_f[who] / span
        with sqlite3.connect(run / "design.sqlite") as db:
            for who, estimate in db.execute("SELECT id,f FROM people JOIN self_relatedness USING(person)"):
                np.testing.assert_allclose(estimate, hbd[who], rtol=0, atol=1.e-9)
            for who, estimate in db.execute("SELECT id,f FROM trio_members"):
                np.testing.assert_allclose(estimate, hbd[who], rtol=0, atol=1.e-9)
    assert set(coverage)==set(cached)
    for key,(expected_r,expected_delta2) in cached.items():
        i,j=key
        np.testing.assert_allclose(coverage[key],genome,atol=1e-7,rtol=0)
        np.testing.assert_allclose([matrix[ids[i],ids[j]],r[key]+corrected[key]],
                                   [expected_r,expected_r],atol=1e-8,rtol=0)
        if native or hbd[i] or hbd[j]:
            assert expected_delta2 is None
        else:
            np.testing.assert_allclose(delta2[key], expected_delta2, atol=1e-8,rtol=0)
    unchanged=0
    for i in ids:
        np.testing.assert_allclose(matrix[ids[i],ids[i]],1+hbd[i],atol=1e-10)
        for j in ids:
            if i<j and (i,j) not in cached:
                np.testing.assert_allclose(matrix[ids[i],ids[j]],hap_r[i,j],atol=1e-8,rtol=0)
                unchanged+=1
    truth=Counter(); truth_coverage=Counter(); kind={}; matrix_cm=np.zeros((3,3))
    for row in records(fixture / "sharing_truth.tsv.gz"):
        key=pair(row); i,j=key
        if i not in ids or j not in ids: continue
        ch=row["chrom"]; k=int(row["state"]); kind[key]=row["relationship"]
        pieces=list(span_intersections([(float(row["start_cm"]),float(row["end_cm"]))],mask[ch]))
        length=sum(b-a for a,b in pieces)
        truth[key]+=k*length/(2*genome)
        truth_coverage[key]+=length
        if key in cached:
            for a,b,pred in calls[key,ch]:
                matrix_cm[k,pred]+=sum(v-u for u,v in span_intersections([(a,b)],pieces))
    assert set(cached)=={k for k,g in kind.items() if g=="sibling"}
    np.testing.assert_allclose(list(truth_coverage.values()),genome,atol=1e-7,rtol=0)
    if not native:
        np.testing.assert_allclose(matrix_cm.sum(),len(cached)*genome,atol=1e-6,rtol=0)
    summary={}
    for name in ("sibling","cousin"):
        pairs=[k for k,v in kind.items() if v==name]
        gold=np.asarray([truth[k] for k in pairs])
        called=np.asarray([matrix[ids[i],ids[j]] for i,j in pairs])
        control=np.asarray([hap_r[k] for k in pairs])
        summary[name]=dict(pairs=len(pairs),mean_true_R=float(gold.mean()),mean_called_R=float(called.mean()),
                           mean_absolute_error_R=float(np.mean(abs(called-gold))),
                           hap_only_mean_absolute_error_R=float(np.mean(abs(control-gold))),
                           correlation=float(np.corrcoef(gold,called)[0,1]))
    assert all(x["mean_absolute_error_R"] < .025 for x in summary.values())
    return dict(mask_cm=genome,truth_checks=summary,checked_hbd_diagonals=len(ids),
                checked_nonsibling_grm_entries=unchanged,checked_sibling_grm_and_design_entries=len(cached),
                correct_sibling_state_fraction_cm=None if native else float(np.trace(matrix_cm)/matrix_cm.sum()),
                true_by_called_sibling_state_cm=None if native else matrix_cm.tolist())


def compare_hap_only(run, control):
    """Check the scope of changes against a hap-IBD-only fit of the same fixture."""
    def kernel(path):
        with np.load(path/"diploid.npz", allow_pickle=False) as z:
            k = sparse.csr_matrix((z["data"],z["indices"],z["indptr"]),shape=tuple(z["shape"]))
            return z["ids"].astype(str), k.toarray()

    ids, combined = kernel(run)
    old_ids, baseline = kernel(control)
    with sqlite3.connect(run/"design.sqlite") as new, sqlite3.connect(control/"design.sqlite") as old:
        if not np.array_equal(ids, old_ids):
            # A full historic GRM contains parent-only rows. Validate the
            # entire design before taking its exact offspring submatrix.
            children = sorted(a[0] for a in new.execute("SELECT id FROM people"))
            np.testing.assert_array_equal(ids, children)
            index = {key:i for i,key in enumerate(old_ids)}
            assert len(index)==len(old_ids) and set(ids) <= set(index)
            rows = [index[key] for key in ids]
            baseline = baseline[np.ix_(rows,rows)]
        else:
            np.testing.assert_array_equal(ids, old_ids)
        native = "R" in next(records(run / "joined/sibling_states.tsv.gz"))
        for table in ("people","trio_members","trio_offspring","trio_lineage","self_relatedness"):
            columns = {"trio_members":"k,id", "self_relatedness":"person"}.get(table,"*") if native else "*"
            query = f"SELECT {columns} FROM {table}"
            assert set(new.execute(query)) == set(old.execute(query)), table
        # This check uses very small synthetic designs only. A prior
        # control may use unpacked SQL rows in a different pair order.
        from snipar.rdr import load_design
        def cross(folder):
            design = load_design(folder/"design.sqlite")
            return sorted((min(i,j), max(i,j), c, q, r, edge)
                          for batch in design.chunks() for i,j,c,q,r,edge in zip(*batch))
        pairs = cross(run)
        assert pairs == cross(control)
        cross_rows = len(pairs)
        query = ("SELECT x.id,y.id,s.r FROM sib_pairs s JOIN people x ON x.person=s.i "
                 "JOIN people y ON y.person=s.j")
        siblings = {tuple(sorted((x,y))): r for x,y,r in new.execute(query)}
        assert set(siblings) == {tuple(sorted((x,y))) for x,y,_ in old.execute(query)}
        def trio_values(db):
            query=("SELECT x.id,y.id,t.r FROM trio_kin t JOIN trio_members x ON x.k=t.i "
                   "JOIN trio_members y ON y.k=t.j")
            return {tuple(sorted((x,y))):r for x,y,r in db.execute(query)}
        old_trio,new_trio = trio_values(old),trio_values(new)
        changes={k for k in old_trio.keys()|new_trio.keys()
                 if abs(old_trio.get(k,0.)-new_trio.get(k,0.))>1e-12}
        for k in changes:
            np.testing.assert_allclose(new_trio.get(k,0.), siblings[k], rtol=0, atol=1e-12)
    changed_diagonal = np.flatnonzero(abs(combined.diagonal() - baseline.diagonal()) > 1.e-12)
    if native:
        typed_siblings = {person for key in siblings for person in key}
        assert all(ids[k] in typed_siblings for k in changed_diagonal)
    else:
        np.testing.assert_array_equal(combined.diagonal(), baseline.diagonal())
    i,j = np.where(np.triu(abs(combined-baseline)>1e-12,1))
    assert all(tuple(sorted((ids[a],ids[b]))) in siblings for a,b in zip(i,j))

    def fit(path):
        item = next(r for r in records(path/"height_joint12.estimates.tsv") if r["method"]=="joint12")
        return dict(h2=float(item["h2"]), working_se=float(item["working_se"]),
                    jackknife_se=float(item["jackknife_se"]) if item["jackknife_se"] else None)
    return dict(cross_pair_rows_unchanged=cross_rows,complete_trio_kin_changes_all_verified_siblings=len(changes),
                changed_grm_dyads_all_verified_siblings=len(i),all_hbd_diagonals_identical=not len(changed_diagonal),
                updated_sibling_diagonals=len(changed_diagonal),
                new_synthetic_height_fit=fit(run),hap_only_synthetic_height_fit=fit(control))
