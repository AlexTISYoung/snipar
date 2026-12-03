"""Exercise v9 resource discovery, native KING batching and snipar using synthetic families."""
import argparse
import csv
import json
import os
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def write(path, data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(data)


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def metadata(release, household, root):
    aux=release/"wgs/short_read/snpindel/aux"
    write(aux/"qc/flagged_samples.tsv","s\tfail_x\n9997\ttrue\n")
    write(release/"known_issues/v9_known_issue_8_wgs.txt","9998\n")
    write(aux/"ancestry/ancestry_preds.tsv","research_id\tpca_features\n"+
          "".join(f"{k}\t[0.01,0.02]\n" for k in household.ravel()))
    height=["id\tsex\tcommon_age\tmeasurement_age\theight_cm"]
    edges=["i.s\tj.s\tkin"]
    for i,row in enumerate(household):
        for j,k in enumerate(row):
            age=[75,70,45,40][j]
            sex=["M","F","M","F"][j]
            measurement="\t" if i==0 and j==3 else f"{age-5}\t{158+i+j}"
            height.append(f"{k}\t{sex}\t{age}\t{measurement}")
        for j,k in [(0,2),(0,3),(1,2),(1,3),(2,3)]:
            edges.append(f"{row[j]}\t{row[k]}\t0.25")
    # The bridge edges test bounded batching in an oversized component.
    for i in range(1,4):
        edges.append(f"{household[i,0]}\t{household[i-1,0]}\t0.105")
    edges.extend(["9997\t1000\t0.25","9998\t1001\t0.23"])
    write(aux/"relatedness/samples_relatedness.tsv","\n".join(edges)+"\n")
    write(root/"omop.tsv","\n".join(height)+"\n")


def genotype_files(release, household, bcftools, root):
    rng=np.random.default_rng(8101)
    directory=release/"wgs/short_read/snpindel/aux/phasing"
    directory.mkdir(parents=True)
    bim=release/"microarray/plink/array.bim"
    bim.parent.mkdir(parents=True)
    sites=6000
    n=len(household)
    positions=np.arange(1,sites+1)*20000
    with bim.open("w") as array,zipfile.ZipFile(root/"maps.zip","w") as maps:
        for number in range(1,23):
            chrom=f"chr{number}"
            # Founder alleles are independent. Gametes switch parental homologue
            # with probability 1.4/sites per interval, independently per child.
            founders=(rng.random((sites,n,4))<rng.uniform(.12,.48,(sites,1,1))).astype(int)
            genotypes=np.empty((sites,n,4,2),dtype=int)
            genotypes[:,:,0,:]=founders[:,:,:2]
            genotypes[:,:,1,:]=founders[:,:,2:]
            for j in [2,3]:
                for parent in [0,1]:
                    switches=(rng.random((sites,n))<1.4/sites).astype(int)
                    choices=(rng.integers(0,2,n)+switches.cumsum(axis=0))%2+2*parent
                    genotypes[:,:,j,parent]=np.take_along_axis(founders,choices[:,:,None],axis=2)[:,:,0]
            calls=np.array(["0|0","0|1","1|0","1|1"])[
                (2*genotypes[:,:,:,0]+genotypes[:,:,:,1]).reshape(sites,-1)]
            maps.writestr(f"plink.chr{number}.GRCh38.map",f"{number} . 0 {positions[0]}\n{number} . 140 {positions[-1]}\n")
            array.writelines(f"{number} rs{number}_{p} 0 {p} A T\n" for p in positions)
            chunks=[("z",0,sites//2),("a",sites//2,sites)] if number==1 else [("b",0,sites)]
            for label,lo,hi in chunks:
                vcf=directory/f"piece_{number}_{label}.vcf"
                gz=str(vcf)+".gz"
                with vcf.open("w") as f:
                    f.write("##fileformat=VCFv4.2\n"+f"##contig=<ID={chrom},length=250000000>\n"
                            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
                    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+
                            "\t".join(map(str,household.ravel()))+"\n")
                    for pos,gt in zip(positions[lo:hi],calls[lo:hi]):
                        f.write("\t".join([chrom,str(pos),".","A","T",".","PASS",".","GT",*gt])+"\n")
                subprocess.run([bcftools,"view","-Oz","-o",gz,vcf],check=True)
                vcf.unlink()
                subprocess.run([bcftools,"index","-t",gz],check=True)


def verify(root,args):
    release=root/"release"
    household=np.arange(1000,1048).reshape(12,4)
    ids={str(k) for k in household.ravel()}
    metadata(release,household,root)
    genotype_files(release,household,args.bcftools,root)
    inputs=root/"inputs"
    subprocess.run([sys.executable,HERE/"v9_height.py","--release",release,"--out",inputs,
                    "--bcftools",args.bcftools,"--map-zip",root/"maps.zip","--pcs","2",
                    "--omop-rows",root/"omop.tsv"],check=True)
    manifest=table(inputs/"manifest.tsv")
    assert len(manifest)==22 and set(manifest[0])=={"chrom","vcf","map","scaffold"}
    assert set((inputs/"candidates.txt").read_text().split())==ids
    assert set((inputs/"excluded.txt").read_text().split())=={"9997","9998"}
    assert len(table(inputs/"phenotypes.tsv"))==47
    assert json.loads((inputs/"audit.json").read_text())["vcf_shards"]["1"]==2
    kinship=release/"wgs/short_read/snpindel/aux/relatedness/samples_relatedness.tsv"
    kingout=root/"king"
    env=dict(os.environ,BCFTOOLS=args.bcftools,PLINK2=args.plink2,KING=args.king,
             PYTHON=sys.executable,KING_BATCH_SIZE="12")
    subprocess.run(["bash",HERE/"relationship_qc.sh",inputs/"manifest.tsv",inputs/"candidates.txt",
                    kingout,kinship],env=env,check=True)
    audit=json.loads((kingout/"relationships.kin_qc.json").read_text())
    assert audit["batch_count"]==5 and audit["oversized_components"]==1
    assert audit["counts"]["FS"]==12 and audit["counts"]["PO"]==48
    subprocess.run([args.snipar_python,HERE/"workbench_inputs.py","pedigree","--king",kingout/"relationships.kin0",
                    "--agesex",inputs/"agesex.tsv","--ids",inputs/"candidates.txt","--kinship",kinship,
                    "--out",root/"families.tsv","--genotyped",root/"genotyped.tsv"],check=True)
    pedigree={r["child_id"]:(r["mother_id"],r["father_id"]) for r in table(root/"families.tsv")}
    expected={str(row[j]):(str(row[1]),str(row[0])) for row in household for j in (2,3)}
    assert pedigree==expected and {r["id"] for r in table(root/"genotyped.tsv")}==ids
    print("PASS: 22 autosomes, 23 VCF shards, 48 typed people, 47 observed heights, "
          "12 FS and 48 PO pairs, 24 children with both parents correctly oriented.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bcftools",default="bcftools")
    p.add_argument("--plink2",default="plink2")
    p.add_argument("--king",default="king")
    p.add_argument("--snipar-python",default=sys.executable)
    p.add_argument("--work",type=Path,help="New directory in which to keep synthetic data and outputs")
    args=p.parse_args()
    if args.work:
        args.work.mkdir(parents=True,exist_ok=False)
        verify(args.work.resolve(),args)
    else:
        with tempfile.TemporaryDirectory() as tmpdir:
            verify(Path(tmpdir),args)


if __name__=="__main__":
    main()
