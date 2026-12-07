"""Build a small synthetic v9 directory to exercise the full Workbench workflow.

Biological full sisters each have a nuclear family with an unrelated partner.
The three observation types are assigned before allele generation. Truth tables
are reserved for the check script. Only released-format inputs enter the fit.
"""
import argparse
import csv
import gzip
from itertools import combinations,combinations_with_replacement
from pathlib import Path
import subprocess
import zipfile
import numpy as np


def write(path,header,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        if header: w.writerow(header.split())
        w.writerows(rows)


def transmit(rng,homologs,cm):
    n,sites,_=homologs.shape
    switch=rng.random((n,sites))<.5*(1-np.exp(-2*cm/100/(sites-1)))
    switch[:,0]=rng.integers(0,2,n)
    copies=np.logical_xor.accumulate(switch,axis=1).astype(int)
    return np.take_along_axis(homologs,copies[:,:,None],axis=2)[:,:,0]


def make(args):
    d=args.out.resolve(); d.mkdir(parents=True,exist_ok=False)
    release=d/"release";aux=release/"wgs/short_read/snpindel/aux"; directory=aux/"phasing"
    directory.mkdir(parents=True)
    truth_rng=np.random.default_rng(10291)
    rng=np.random.default_rng(8664)
    pairs=list(combinations_with_replacement(range(3),2))*4
    n=len(pairs);sites=args.sites
    # Within each extended family: mother, father, first child, second child, repeated.
    ids=np.arange(10001,10001+8*n).reshape(n,8)
    keep=np.ones((n,8),bool)
    kin={}; heights=[]; anc=[]; roles=[]; child_pairs=[]
    for group,types in enumerate(pairs):
        for home,count in enumerate(types):
            m,f,x,y=ids[group,4*home:4*home+4]
            keep[group,4*home:4*home+2]=[count>0,count==2]
            roles.extend([(str(k),str(m) if count else "0",str(f) if count==2 else "0",count) for k in (x,y)])
            for idx,(k,sex,age) in enumerate(zip((m,f,x,y),("F","M","F","M"),(66,69,34,30))):
                if not keep[group,4*home+idx]:
                    continue
                age=age+truth_rng.integers(-4,5)
                pc=truth_rng.normal(size=2)
                anc.append((k,'['+','.join(map(str,pc))+']'))
                h=165+7*(sex=="M")+.05*age+4*truth_rng.normal()
                measured=(idx>=2 and not (group==0 and home==0 and idx==3))
                heights.append((k,sex,age,age-2 if measured else "",h if measured else ""))
            for a,b in [(m,x),(m,y),(f,x),(f,y),(x,y)]:
                if a in ids[group,keep[group]] and b in ids[group,keep[group]]:
                    kin[min(a,b),max(a,b)]=.25
        a,b=ids[group,0],ids[group,4]
        if keep[group,0] and keep[group,4]:
            kin[a,b]=.25
        for mi in [0,4]:
            if keep[group,mi]:
                for ch in ids[group,4-mi+2:4-mi+4]:
                    kin[min(ids[group,mi],ch),max(ids[group,mi],ch)]=.125
        for i,j in combinations([2,3,6,7],2):
            child_pairs.append((group,i,j))
    truth_pairs=list(child_pairs) + [(g,0,4) for g in range(n) if keep[g,0] and keep[g,4]]
    selected=ids[keep]
    kin[9997,int(selected[0])]=.25;kin[9998,int(selected[0])]=.25
    write(aux/"relatedness/samples_relatedness.tsv","i.s j.s kin",[(a,b,v) for (a,b),v in kin.items()])
    write(aux/"qc/flagged_samples.tsv","s fail_x",[(9997,'true')])
    write(release/"known_issues/v9_known_issue_8_wgs.txt",None,[(9998,)])
    write(aux/"ancestry/ancestry_preds.tsv","research_id pca_features",anc)
    write(d/"clinical.tsv","id sex common_age measurement_age height_cm",heights)
    write(d/"offspring_truth.tsv","id typed_mother typed_father nparents",roles)
    bim=release/"microarray/plink/cohort.bim";bim.parent.mkdir(parents=True)
    bp=10000*(1+np.arange(sites));cm=110.
    true_r=np.zeros(len(child_pairs)); gtstrings=np.array(["0|0","0|1","1|0","1|1"])
    with bim.open("w") as panel, zipfile.ZipFile(d/"maps.zip","w") as maps, gzip.open(
            d/"sharing_truth.tsv.gz", "wt") as truth_file:
        writer = csv.writer(truth_file, delimiter="\t", lineterminator="\n")
        writer.writerow(("id1", "id2", "relationship", "chrom", "start_cm", "end_cm", "state"))
        # Crossovers are localized between markers. Score both callers on these
        # midpoint-defined intervals, clipped to the actual common analysis mask.
        boundaries = np.r_[0., (np.arange(1, sites) - .5) * cm / (sites - 1), cm]
        for chrom in range(1,23):
            contig=f"chr{chrom}"
            maps.writestr(f"chr{chrom}.map",f"{chrom} . 0 {bp[0]}\n{chrom} . {cm} {bp[-1]}\n")
            panel.writelines(f"{chrom} rs{chrom}_{site} 0 {site} A G\n" for site in bp)
            label=np.zeros((n,sites,8,2),dtype=np.int16)
            def founders(start):
                return np.broadcast_to(np.arange(start,start+2),(n,sites,2))
            for h in (0,1):
                offset=4*h
                label[:,:,offset,0]=transmit(rng,founders(0),cm)
                label[:,:,offset,1]=transmit(rng,founders(2),cm)
                label[:,:,offset+1,:]=founders(4+2*h)
                for j in (2,3):
                    label[:,:,offset+j,0]=transmit(rng,label[:,:,offset,:],cm)
                    label[:,:,offset+j,1]=transmit(rng,label[:,:,offset+1,:],cm)
            for t,(g,i,j) in enumerate(child_pairs):
                matches=label[g,:,i,:,None]==label[g,:,j,None,:]
                true_r[t]+=matches.sum()/(2*sites*22)
            for g,i,j in truth_pairs:
                state = (label[g,:,i,:,None] == label[g,:,j,None,:]).sum(axis=(1,2))
                edges = np.r_[0, np.flatnonzero(np.diff(state)) + 1, sites]
                kind = "sibling" if (i,j) == (0,4) or i//4 == j//4 else "cousin"
                writer.writerows((ids[g,i], ids[g,j], kind, contig, boundaries[a], boundaries[b], state[a])
                                 for a,b in zip(edges,edges[1:]))
            variants=rng.random((n,sites,8))<rng.uniform(.20,.48,(1,sites,1))
            obs=np.take_along_axis(variants[:,:,None,:],label,axis=3)
            # Phase orientation switches mid-chromosome on a subset of sample-chromosomes.
            flip=rng.integers(0,2,(n,1,8),dtype=np.int8)
            switch=rng.random((n,1,8))<.24
            flip=(flip ^ (switch & (np.arange(sites)[None,:,None]>=sites//2))).astype(bool)
            code=np.where(flip,2*obs[:,:,:,1]+obs[:,:,:,0],2*obs[:,:,:,0]+obs[:,:,:,1])
            genotypes=gtstrings[code.transpose(1,0,2)[:,keep]]
            chunks=[("z",0,sites//2),("a",sites//2,sites)] if chrom==1 else [("b",0,sites)]
            for key,lo,hi in chunks:
                plain=directory/f"shard_{chrom}_{key}.vcf"; compressed=str(plain)+".gz"
                with plain.open("w") as f:
                    f.write(f"##fileformat=VCFv4.2\n##contig=<ID={contig},length=250000000>\n")
                    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
                    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+"\t".join(map(str,selected))+"\n")
                    for pos,gts in zip(bp[lo:hi],genotypes[lo:hi]):
                        f.write(f"{contig}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t"+"\t".join(gts)+"\n")
                subprocess.run([args.bcftools,"view","-Oz","-o",compressed,plain],check=True)
                plain.unlink()
                subprocess.run([args.bcftools,"index","-t",compressed],check=True)
    write(d/"relationships_truth.tsv","id1 id2 relationship true_R",[
        (ids[g,i],ids[g,j],"sibling" if i//4==j//4 else "cousin",true_r[k])
        for k,(g,i,j) in enumerate(child_pairs)])
    print(f"{n} extended families, {len(selected)} observed genomes, 22 autosomes, {sites} sites per autosome")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--bcftools",default="bcftools")
    p.add_argument("--sites",type=int,default=6000)
    make(p.parse_args())
