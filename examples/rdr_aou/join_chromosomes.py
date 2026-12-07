"""Validate and join disjoint chromosome shards, with exactly one header per TSV."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import shutil
import tempfile


def join_sibling_states(chromosomes, shards, joined, chromosome_qc, ids):
    """Count and check the states while copying; hold just the dyad roster in memory."""
    header = b"id1\tid2\tchrom\tstart_cm\tend_cm\tstate\n"
    expected = None
    samples = {i.encode() for i in ids}
    reports = []
    with gzip.open(joined/"sibling_states.tsv.gz", "wb") as dest:
        dest.write(header)
        for chrom, summary in zip(chromosomes, chromosome_qc):
            prefix = shards/chrom/chrom
            qc = json.loads(Path(str(prefix)+".sibling_ibd.json").read_text())
            n, markers, intervals = (qc.get(k) for k in ("sibling_pairs","retained_markers","state_intervals"))
            support = qc.get("native_marker_support_cm")
            if (qc.get("chromosome") != chrom or qc.get("caller") != "snipar_phased" or
                    any(type(x) is not int or x < 0 for x in (n, markers, intervals)) or
                    markers > summary["markers"]):
                raise ValueError(f"{chrom}: invalid phased sibling caller QC")
            if n == 0:
                if markers != 0 or intervals != 0 or support is not None:
                    raise ValueError(f"{chrom}: empty sibling roster has nonempty native calls")
            elif (markers < 2 or not n <= intervals <= n*markers or
                    not isinstance(support,(int,float)) or not math.isfinite(support) or support <= 0):
                raise ValueError(f"{chrom}: inconsistent native sibling coverage QC")
            pairs = set()
            count = 0
            with gzip.open(str(prefix)+".sibling_states.tsv.gz","rb") as src:
                if src.readline() != header:
                    raise ValueError(f"{chrom}: invalid phased sibling state header")
                for line in src:
                    a,b,c,lo,hi,state = line.rstrip(b"\r\n").split(b"\t")
                    start, end = float(lo), float(hi)
                    if (a == b or a not in samples or b not in samples or c != chrom.encode()
                            or state not in (b"0", b"1", b"2") or not math.isfinite(start)
                            or not math.isfinite(end) or end <= start):
                        raise ValueError(f"{chrom}: invalid phased sibling state row")
                    pairs.add((a,b) if a<b else (b,a))
                    count += 1
                    dest.write(line)
            if len(pairs) != n or count != intervals or (expected is not None and pairs != expected):
                raise ValueError(f"{chrom}: phased sibling roster or interval count disagrees between shards and QC")
            expected = pairs
            reports.append(qc)
    (joined/"sibling_qc.json").write_text(json.dumps(reports,indent=2)+"\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("manifest","shards","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--allow-subset",action="store_true",help="for mapped-chromosome pilots")
    a=p.parse_args()
    with a.manifest.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    ch=[r["chrom"] for r in rows]
    auto=[c.removeprefix("chr") for c in ch]
    if len(set(auto))!=len(auto) or any(c not in set(map(str,range(1,23))) for c in auto):
        raise ValueError("manifest must contain unique autosomes")
    if not a.allow_subset and set(auto)!=set(map(str,range(1,23))):
        raise ValueError("expected all 22 autosomes; --allow-subset is for pilot analyses")
    if not ch or a.out.exists():
        raise ValueError("require chromosome rows and a new output directory")
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=a.out.parent) as tmp:
        tmp=Path(tmp)
        out=tmp/"joined"
        out.mkdir()
        qcs=[json.loads((a.shards/c/(c+".qc.json")).read_text()) for c in ch]
        if any(q["chromosome"]!=c or q["markers"]<2 for c,q in zip(ch,qcs)):
            raise ValueError("incomplete chromosome or mismatched manifest")
        same_ids=None
        for c in ch:
            ids=(a.shards/c/"ids").read_text().splitlines()
            if same_ids is not None and ids!=same_ids:
                raise ValueError("different sample lists across chromosomes")
            same_ids=ids
        join_sibling_states(ch, a.shards, out, qcs, same_ids)
        suffixes=["segments.tsv.gz","mask.tsv","origins.tsv","trio_origin_check.tsv"]
        hbd=[(a.shards/c/(c+".hbd.tsv.gz")).is_file() for c in ch]
        if any(hbd) and not all(hbd):
            raise ValueError("only some chromosomes provide HBD")
        if all(hbd):
            suffixes.append("hbd.tsv.gz")
        for suffix in suffixes:
            opener=gzip.open if suffix.endswith(".gz") else open
            with opener(out/suffix,"wb") as dest:
                header=None
                for c in ch:
                    with opener(a.shards/c/(c+"."+suffix),"rb") as src:
                        h=src.readline()
                        if header is None:
                            header=h
                            dest.write(h)
                        elif h!=header:
                            raise ValueError("inconsistent shard headers")
                        shutil.copyfileobj(src,dest)
        (out/"chromosome_qc.json").write_text(json.dumps(qcs,indent=2)+"\n")
        out.rename(a.out)


if __name__=="__main__":
    main()
