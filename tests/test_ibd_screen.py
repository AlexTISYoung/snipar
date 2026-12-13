"""Selection is local to a chromosome, symmetric in siblings, and checked against both forced fits."""
from contextlib import ExitStack

import h5py
import numpy as np
import pytest

from snipar import ibd_screen as screen
from snipar.ibd_hbd_io import FamilyHBDInference, options
from snipar.ibd_prephase import pack_phased
from snipar.scripts import ibd


def fixture(n=251):
    rng = np.random.default_rng(2628)
    cm = np.linspace(0, 4, n)
    return cm, np.zeros(n, np.int8), rng.integers(0, 2, (4, n, 2), dtype=np.int8)


def test_homozygosity_in_child_or_parent():
    cm, state, calls = fixture()
    assert screen.choose(cm, state, calls) == screen.ORDINARY
    for who in range(4):
        x = calls.copy()
        x[who, :, 1] = x[who, :, 0]
        x[who, 125, 1] ^= 1
        assert screen.choose(cm, state, x) == screen.ROH
    calls[0, 1, 0] = -1
    assert screen.choose(cm, state, calls) == screen.MISSING


def test_one_matching_copy_is_informative_without_homozygosity():
    cm, state, calls = fixture()
    calls[1,:,1] = calls[0,:,0]
    for x in (calls, calls[[1,0,2,3]], calls[:,:,::-1]):
        assert screen.choose(cm, state, x) == screen.EXTRA
        assert screen.choose(cm, state+1, x) == screen.ORDINARY
    calls[1,:,0] = calls[0,:,1]
    calls[1,::2] = calls[1,::2,::-1]
    assert screen.choose(cm, state+1, calls) == screen.EXTRA
    assert screen.choose(cm, state+2, calls) == screen.ORDINARY


def test_breaks_missingness_and_support():
    cm, state, calls = fixture()
    assert screen.support(cm)
    assert not screen.support(cm[:95])
    assert not screen.support(cm*.1)
    assert not screen.support(cm*4.)
    assert not screen.support(np.linspace(0,3,1600))
    calls[1,:,1] = calls[0,:,0]
    state[::120] = 1
    assert screen.choose(cm, state, calls) == screen.ORDINARY
    state[:] = 0
    cm[100:] += .6
    cm[200:] += .6
    assert screen.choose(cm, state, calls) == screen.ORDINARY
    with pytest.raises(ValueError,match="Unknown"):
        screen.counts([55])


def test_scan_matches_enumeration():
    rng = np.random.default_rng(1920)
    for _ in range(35):
        cm = np.cumsum(rng.choice([.018, .025, .6], 165, p=[.72,.27,.01]))
        error = rng.random(len(cm)) < .009
        gt = np.zeros((1, len(cm), 2), np.int8)
        gt[0,:,1] = error
        state = np.zeros(len(cm), np.int8)
        expected = any(error[i:j+1].sum() <= 1 and np.diff(cm[i:j+1]).max() <= .5
                       for i in range(len(cm)) for j in range(i+99, len(cm)) if cm[j]-cm[i] >= 2)
        assert bool(screen._run(cm,state,gt,0,0,1)) == expected


def test_cli_options():
    p=ibd.parser
    base=["--vcf","t.vcf","--pedigree","p"]
    assert options(p.parse_args(base)) is None
    assert options(p.parse_args(base+["--auto-hbd"]))["adaptive"]
    assert not options(p.parse_args(base+["--hbd"])).get("adaptive")
    with pytest.raises(SystemExit):
        p.parse_args(base+["--hbd","--auto-hbd"])


def test_posterior_switch_at_family_level(tmp_path):
    cm, _, gt = fixture()
    gt[3,:,1] = gt[3,:,0]
    n = len(cm)
    packed=np.zeros((4,(n+1)//2),dtype=np.uint8)
    pack_phased(gt,packed)
    pairs=np.array([[0,1],[2,3]])
    class Ordinary:
        batch_size=8
        def __call__(self,rows):
            p = np.zeros((len(rows),n,3),dtype=np.float32)
            p[:]=[.1,.6,.3]
            return np.ones((len(rows),n),np.int8), p
    full = options(ibd.parser.parse_args(["--hbd","--vcf","t.vcf","--pedigree","p"]))
    with ExitStack() as stack:
        def fit(automatic, **kw):
            model=FamilyHBDInference(
                stack,packed,1,np.arange(n),np.full(n,.4),cm,np.ones(n),np.full(n,.001),.002,
                pairs,[],1,ids=np.array(["a","b","c","d"]),alleles=np.tile(["A","T"],(n,1)),
                phased=True,duos=[],roles=[],parental_maps=None,save=True,options=dict(full,adaptive=automatic,**kw),
                ordinary=Ordinary() if automatic else None,
            )
            return model(pairs,None,[])
        _,post,out=fit(True)
        np.testing.assert_array_equal(out.reason,[screen.ORDINARY,screen.ROH])
        np.testing.assert_array_equal(out.sharing[0,:,:2],0.)
        np.testing.assert_allclose(out.sharing[0,:,2],.6,atol=1.e-7)
        _,forced,common=fit(False)
        np.testing.assert_array_equal(out.sharing[1],common.sharing[1])
        np.testing.assert_array_equal(post[1],forced[1])
        _,_,blocked=fit(True, screen_excluded=["a"])
        np.testing.assert_array_equal(blocked.reason,[screen.SIBSHIP,screen.ROH])
        assert len([x for x in out.families if x is not None])==1
        with h5py.File(tmp_path/"summary.h5","w") as h:
            out.write(h,0)
            np.testing.assert_array_equal(h["hbd/selection"][:],out.reason)
            assert h["hbd/selection"].attrs["codes"].split()==list(screen.REASONS)
            assert len(h["hbd/families"])==1


def test_automatic_phased_vcf_matches_forced_models(tmp_path):
    cm, _, g=fixture()
    g[3,:,1]=g[3,:,0]
    f=tmp_path/"geno.vcf"
    pos=20000000+np.arange(len(cm))*10000
    with f.open("w") as out:
        out.write("##fileformat=VCFv4.2\n##contig=<ID=22>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\n")
        for j,site in enumerate(g.transpose(1,0,2)):
            print(22,pos[j],f"rs{j}","A","T",".","PASS",".","GT",*(f"{a}|{b}" for a,b in site),sep="\t",file=out)
    ped=tmp_path/"ped"
    ped.write_text("FID IID FATHER_ID MOTHER_ID\nf a fa ma\nf b fa ma\ng c fb mb\ng d fb mb\n")
    ref=tmp_path/"ref"
    ref.write_text("CHR SNP BP A1 A2 AF L2\n"+"".join(
        f"22 rs{i} {p} A T .4 1\n" for i,p in enumerate(pos)))
    gm=tmp_path/"gmap"
    np.savetxt(gm,np.column_stack([pos,cm]),header="pposition gposition",comments="",fmt=["%d","%.10g"])
    base=["--vcf",str(f),"--pedigree",str(ped),"--ibd-reference",str(ref),"--map",str(gm),
          "--posterior","--no-quality-filter","--p_error",".001","--threads","1"]
    def fit(name, mode):
        ibd.main(ibd.parser.parse_args([*base,*mode,"--out",str(tmp_path/(name+"@"))]))
        with h5py.File(tmp_path/(name+"22.ibd.posterior.hdf5")) as h:
            auto=h["hbd/selection"][:] if "hbd/selection" in h else None
            return h["probabilities"][:],h["hbd/sharing"][:] if "hbd" in h else None,auto
    ordinary=fit("o",[])
    general=fit("g",["--hbd"])
    check=fit("s",["--auto-hbd"])
    np.testing.assert_array_equal(check[2],[0,1])
    np.testing.assert_array_equal(check[0][0],ordinary[0][0])
    np.testing.assert_array_equal(check[0][1],general[0][1])
    np.testing.assert_array_equal(check[1][1],general[1][1])
    np.testing.assert_allclose(check[1][0,:,2],.5*ordinary[0][0,:,1]+ordinary[0][0,:,2],atol=1.e-7)
    dosage=fit("u",["--unphased-ibd","--auto-hbd"])
    np.testing.assert_array_equal(dosage[2],[screen.UNPHASED]*2)
