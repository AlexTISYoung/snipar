"""Check real shard serialization, including zero-sibling and stale QC cases."""
import gzip
import importlib.util
import json
from pathlib import Path

import pytest


source = Path(__file__).resolve().parents[1]/"examples/rdr_aou/join_chromosomes.py"
spec = importlib.util.spec_from_file_location("aou_join_sibling_test", source)
join = importlib.util.module_from_spec(spec)
spec.loader.exec_module(join)
HEADER = "id1\tid2\tchrom\tstart_cm\tend_cm\tstate\n"
CHROMS = ["chr1","chr2"]
IDS = ["a","b","c"]


def shard(directory, chrom, rows, header=HEADER, **changes):
    dst = directory/chrom
    dst.mkdir(exist_ok=True)
    with gzip.open(dst/(chrom+".sibling_states.tsv.gz"),"wt") as f:
        f.write(header)
        for a,b in rows:
            print(a,b,chrom,0,4,1,sep="\t",file=f)
    qc = dict(chromosome=chrom,caller="snipar_phased",sibling_pairs=len(rows),
              retained_markers=3 if rows else 0, state_intervals=len(rows),
              native_marker_support_cm=4. if rows else None)
    qc.update(changes)
    (dst/(chrom+".sibling_ibd.json")).write_text(json.dumps(qc))


def check(tmp):
    join.join_sibling_states(CHROMS,tmp,tmp,[{"markers":4},{"markers":4}],IDS)


@pytest.mark.parametrize("pairs", [[],[("a","b"),("b","c")]])
def test_joins_and_saves_sibling_caller_evidence(tmp_path,pairs):
    for ch in CHROMS:
        shard(tmp_path,ch,pairs)
    check(tmp_path)
    qc = json.loads((tmp_path/"sibling_qc.json").read_text())
    assert [r["sibling_pairs"] for r in qc] == [len(pairs),len(pairs)]
    with gzip.open(tmp_path/"sibling_states.tsv.gz","rt") as f:
        assert f.readline() == HEADER
        assert len(list(f)) == 2*len(pairs)


@pytest.mark.parametrize("rows,overrides",[
    ([("a","b")], {"chromosome":"chr19"}),
    ([("a","b")], {"caller":"other"}),
    ([("a","b")], {"state_intervals":2}),
    ([("a","b")], {"sibling_pairs":2}),
    ([("a","b")], {"retained_markers":5}),
    ([("a","c")], {}),
    ([("a","b")], {"header":"chrom\tstate\n"}),
    ([], {"retained_markers":3}),
])
def test_rejects_mismatched_sibling_shard(tmp_path,rows,overrides):
    shard(tmp_path,"chr1",[("a","b")])
    shard(tmp_path,"chr2",rows,**overrides)
    with pytest.raises(ValueError):
        check(tmp_path)
