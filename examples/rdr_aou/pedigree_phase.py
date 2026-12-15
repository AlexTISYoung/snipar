"""Apply standalone duoHMM to an observed autosomal SNP scaffold before hap-IBD."""
import argparse
import csv
import hashlib
import json
from itertools import zip_longest
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from workbench_inputs import genetic_map


def sample_file(pedigree, samples, dest):
    typed = set(samples)
    if len(typed) != len(samples) or "0" in typed:
        raise ValueError("Expected unique nonzero sample IDs")
    parentage = {}
    sex = {}
    with pedigree.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    for row in rows:
        child = row["child_id"]
        if child not in typed:
            continue
        if child in parentage:
            raise ValueError(f"Repeated pedigree child {child}")
        parents = [row[key] if row[key] in typed else "0" for key in ("father_id","mother_id")]
        if child in parents or (parents[0] != "0" and parents[0] == parents[1]):
            raise ValueError(f"Inconsistent parents for {child}")
        parentage[child] = parents
        for role, parent in enumerate(parents, 1):
            if parent != "0" and sex.setdefault(parent,role) != role:
                raise ValueError(f"Incompatible parent roles for {parent}")
    with dest.open("w") as f:
        print("ID_1 ID_2 missing father mother sex plink_pheno\n0 0 0 D D D B", file=f)
        for iid in samples:
            print(iid,iid,0,*parentage.get(iid,["0","0"]),sex.get(iid,0),-9,file=f)
    return parentage


def export_haps(bcf, vcf, chrom, samples, parentage, dest):
    n = len(samples)
    idx = {iid:i for i,iid in enumerate(samples)}
    edges = [(idx[c],idx[p]) for c,pp in parentage.items() for p in pp if p != "0"]
    trios = [(idx[c],idx[pp[0]],idx[pp[1]]) for c,pp in parentage.items() if "0" not in pp]
    child,parent = np.asarray(edges,dtype=int).reshape(-1,2).T
    tri,dad,mom = np.asarray(trios,dtype=int).reshape(-1,3).T
    duo_errors = trio_errors = 0
    fmt = r"%CHROM\t%POS\t%REF\t%ALT\t[%GT]\n"
    with subprocess.Popen([bcf,"query","-f",fmt,vcf], stdout=subprocess.PIPE) as query, dest.open("wb") as f:
        last = count = 0
        for row in query.stdout:
            c,pos,ref,alt,raw = row.rstrip(b"\n").split(b"\t")
            if c.decode() != chrom or int(pos) <= last:
                raise ValueError("VCF requires a single contig with increasing unique positions")
            g = np.frombuffer(raw,dtype="S1").reshape(n,3)
            if np.any(g[:,1]!=b"|") or not np.isin(g[:,::2], [b"0",b"1"]).all():
                raise ValueError("Expected nonmissing phased biallelic diploid genotypes")
            dose = (g[:,::2]==b"1").sum(axis=1)
            duo_errors += int(np.count_nonzero(np.abs(dose[child]-dose[parent])==2))
            lower = (dose[dad]==2).astype(int)+(dose[mom]==2)
            upper = (dose[dad]>0).astype(int)+(dose[mom]>0)
            trio_errors += int(np.count_nonzero((dose[tri]<lower)|(dose[tri]>upper)))
            # A marker key derived from position avoids missing or duplicate release rsIDs.
            f.write(b" ".join((c,c+b"_"+pos,pos,ref,alt))+b" ")
            data = np.empty((n,4), dtype="S1")
            data[:,::2], data[:,1::2] = g[:,::2], b" "
            f.write(data.tobytes()[:-1]+b"\n")
            last = int(pos)
            count += 1
        if query.wait() or count < 2:
            raise ValueError("Scaffold query failed or too few markers")
    return dict(markers=count, typed_edges=len(edges), complete_trios=len(trios),
                opposite_homozygous_edge_genotypes=duo_errors,
                mendelian_inconsistent_trio_genotypes=trio_errors)


def checked_vcf(raw, refined, path, chrom, samples):
    n = len(samples)
    with raw.open("rb") as a, refined.open("rb") as b, path.open("wb") as out:
        header = ('##fileformat=VCFv4.2\n##contig=<ID='+chrom+'>\n'
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">\n'
                  '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+"\t".join(samples)+"\n")
        out.write(header.encode())
        reversed_calls = heterozygotes = 0
        for before, after in zip_longest(a,b):
            if before is None or after is None:
                raise ValueError("duoHMM changed the marker count")
            old = before.split(None,5)
            new = after.split(None,5)
            if old[:5]!=new[:5]:
                raise ValueError("duoHMM changed marker identity or order")
            x = np.frombuffer(old[5].strip().replace(b" ",b""),np.uint8).reshape(n,2)
            y = np.frombuffer(new[5].strip().replace(b" ",b""),np.uint8).reshape(n,2)
            if (np.any((y!=48)&(y!=49)) or np.any(x.sum(axis=1)!=y.sum(axis=1))):
                raise ValueError("duoHMM changed an observed allele dosage")
            reversed_calls += int(np.count_nonzero(x[:,0]!=y[:,0]))
            heterozygotes += int(np.count_nonzero(x[:,0]!=x[:,1]))
            c,key,pos,ref,alt = new[:5]
            out.write(b"\t".join((c,pos,key,ref,alt,b".",b"PASS",b".",b"GT"))+b"\t")
            data = np.empty((n,4),dtype=np.uint8)
            data[:,::2],data[:,1],data[:,3] = y,124,9
            out.write(data.tobytes()[:-1]+b"\n")
    return reversed_calls,heterozygotes


def run(args):
    samples = subprocess.check_output([args.bcftools,"query","-l",args.vcf],text=True).splitlines()
    bp, cm = genetic_map(args.map,args.chrom)
    with TemporaryDirectory(dir=args.out.parent) as temporary:
        stage = Path(temporary)
        inp,out = stage/"input", stage/"corrected"
        parentage = sample_file(args.pedigree,samples,inp.with_suffix(".sample"))
        executable = shutil.which(args.duohmm)
        if not any(p != "0" for pp in parentage.values() for p in pp):
            # No typed parent-child edge on this roster. Preserve the released phase.
            shutil.copyfile(args.vcf,args.out)
            info = dict(engine="no typed parent–child edge", typed_edges=0)
        else:
            if not executable:
                raise FileNotFoundError(f"Standalone duoHMM executable unavailable: {args.duohmm}")
            gm = stage/"map.txt"
            rates = 1e6*np.diff(cm)/np.diff(bp)
            with gm.open("w") as f:
                print("position COMBINED_rate(cM/Mb) Genetic_Map(cM)",file=f)
                for p,r,m in zip(bp,np.r_[rates,rates[-1]],cm):
                    print(int(p),float(r),float(m),file=f)
            stats = export_haps(args.bcftools,args.vcf,args.chrom,samples,parentage,inp.with_suffix(".haps"))
            with args.log.open("w") as stream:
                subprocess.run([executable,"-H",inp,"-M",gm,"-O",out],check=True,stdout=stream,stderr=subprocess.STDOUT)
            if inp.with_suffix(".sample").read_bytes()!=out.with_suffix(".sample").read_bytes():
                raise ValueError("duoHMM changed the sample metadata or order")
            v = stage/"refined.vcf"
            flipped,het = checked_vcf(inp.with_suffix(".haps"),out.with_suffix(".haps"),v,args.chrom,samples)
            subprocess.run([args.bcftools,"view","-Oz","-o",args.out,v],check=True)
            info = dict(engine="standalone duoHMM",**stats,heterozygotes=het,
                        heterozygote_orders_reversed=flipped,changed_dosages=0,
                        executable_sha256=hashlib.sha256(Path(executable).read_bytes()).hexdigest())
        info.update(chromosome=args.chrom,samples=len(samples))
        args.qc.write_text(json.dumps(info,indent=2)+"\n")


if __name__ == "__main__":
    from snipar.map import add_map_argument

    p = argparse.ArgumentParser(description=__doc__)
    add_map_argument(p)
    for key in ("vcf","pedigree","out","qc","log"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--chrom",required=True)
    p.add_argument("--bcftools",default="bcftools")
    p.add_argument("--duohmm",default="duohmm")
    run(p.parse_args())
