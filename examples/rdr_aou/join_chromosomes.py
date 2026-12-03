"""Validate and join disjoint chromosome shards, with exactly one header per TSV."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import shutil
import tempfile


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
