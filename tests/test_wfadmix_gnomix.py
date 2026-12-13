import gzip
import json
import pytest

from snipar.wfadmix.lai import main
from snipar.wfadmix.phase import digest


def example(root, issue=""):
    paths = {key: root/name for key, name in
             [("phased", "q.vcf"), ("fb", "out.fb"), ("msp", "out.msp")]}
    paths["phased"].write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n"+
        "".join(f"22\t{pos}\t.\tG\tC\t.\tPASS\t.\tGT\t0|1\n" for pos in (10,20,50)))
    msp = ("#Subpopulation order/codes: R=0\tS=1\n"
           "#chm\tspos\tepos\tsgpos\tegpos\tn snps\ts1.0\ts1.1\n"
           "22\t10\t20\t0\t0.01\t2\t0\t1\n"
           "22\t50\t50\t0.1\t0.1\t1\t1\t1\n")
    fb = ("#reference_panel_population:\tR\tS\n"
          "chromosome\tphysical position\tgenetic_position\tgenetic_marker_index\t"
          "s1:::hap1:::R\ts1:::hap1:::S\ts1:::hap2:::R\ts1:::hap2:::S\n"
          "22\t15\t0.005\t.\t0.9\t0.1\t0\t1\n"
          "22\t50\t0.1\t.\t0.1\t0.9\t0\t1\n")
    if issue=="grid":
        msp = msp.replace("\t20\t", "\t21\t")
    if issue=="phase_order":
        fb = fb.replace("hap2","hap1")
    if issue=="call":
        fb = fb.replace("0.1\t0.9","0.9\t0.1")
    if issue=="sum":
        fb = fb.replace("0.1\t0.9","0.4\t0.9")
    if issue=="length":
        fb = fb.rsplit("\n",2)[0]+"\n"
    paths["msp"].write_text(msp)
    paths["fb"].write_text(fb)
    manifest = dict(phase=(issue=="rephase"), **{k+"_sha256":digest(p) for k,p in paths.items()})
    (root/"run.json").write_text(json.dumps(manifest))
    if issue in paths:
        paths[issue].write_text("new")
    main(["gnomix","--prefix",str(root/"out"),"--phased",str(paths["phased"]),
          "--manifest",str(root/"run.json"),"--out",str(root/"calls.tsv.gz")])


def test_exact_grid(tmp_path):
    example(tmp_path)
    with gzip.open(tmp_path/"calls.tsv.gz","rt") as f:
        assert f.read().splitlines()[1:]==[
            "22\t10\ts1\tR\tS\t0.9\t1", "22\t20\ts1\tR\tS\t0.9\t1", "22\t50\ts1\tS\tS\t0.9\t1"]


@pytest.mark.parametrize("issue",["rephase","phased","fb","msp","phase_order","grid","call","sum","length"])
def test_unmatched_window(tmp_path, issue):
    with pytest.raises(ValueError):
        example(tmp_path, issue)
    assert not (tmp_path/"calls.tsv.gz").exists()
