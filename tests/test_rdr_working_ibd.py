"""Exact and stochastic GRDR propagation with fitted genome-wide working covariance."""
import csv
import json
import numpy as np
from scipy import optimize,sparse

from snipar.rdr_power.contrast import error_modes,sibling_basis
from snipar.rdr_power.quadratic import Quadratic
from snipar.rdr_power.working_ibd import ContrastInfluence,IBDCovariance,RatioInfluence,model_se


def test_projected_covariance_fit_and_noncommuting_ratio_trace():
    rng=np.random.default_rng(12931)
    n=51; family=np.repeat(np.arange(17),3); x=np.column_stack([np.ones(n),rng.normal(size=n)])
    f=np.eye(17)[family]
    full=rng.normal(size=(n,70));k=full@full.T/70
    mod=IBDCovariance(sparse.csr_matrix(k),family,x)
    p=np.eye(n)-x@np.linalg.pinv(x)
    mats=[p@v@p for v in [k,f@f.T,np.eye(n)]]
    z=rng.normal(size=n);y=p@z;design=np.stack([m.ravel() for m in mats],axis=1)
    np.testing.assert_allclose(mod.trace_gram,design.T@design,rtol=1e-12)
    direct=optimize.nnls(design,np.outer(y,y).ravel())[0]
    np.testing.assert_allclose(mod.fit(z),direct,atol=1e-10)
    u0=rng.normal(size=(n,2));s=np.array([[0.,.02],[.02,-.01]])
    a=rng.normal(size=(n,n));a=(a+a.T)/100
    q=Quadratic(sparse.csr_matrix(a),u0,s)
    t=sibling_basis(family);lam,modes,_=error_modes(sparse.csr_matrix(k),t,x-x.mean(0))
    u=t.T@modes
    c=(lam-lam.mean())/np.sum((lam-lam.mean())**2)
    spec=ContrastInfluence(t,modes,c)
    b=RatioInfluence(mod,[q],[.7],.31,spec,.3)
    gold=p@(.7*(a+u0@s@u0.T)+.3*(u*c)@u.T-.31*np.eye(n)/n)@p
    np.testing.assert_allclose(b.apply(np.eye(n)),gold,atol=1e-11)
    theta=np.array([.45,.2,.35]);v=theta[0]*k+theta[1]*f@f.T+theta[2]*np.eye(n)
    out=model_se(mod,theta,b,.96)
    ref=np.sqrt(2*np.trace(gold@v@gold@v))/.96
    assert out['trace_method']=='exact' and out['numerical_se_mcse']==0
    np.testing.assert_allclose(out['se'],ref,rtol=1e-12)
    assert not np.isclose(ref,np.sqrt(2*np.sum((gold@v)**2))/.96)


def test_rademacher_trace_draws_and_singleton_nuisance():
    rng=np.random.default_rng(8412);n=420
    k=sparse.diags([np.full(n-1,.22),np.ones(n),np.full(n-1,.22)],[-1,0,1],format="csr")
    m=IBDCovariance(k,np.arange(n),np.ones((n,1)))
    assert m.fit(rng.normal(size=n))[1]==0
    q=Quadratic(sparse.diags(rng.normal(size=n)/n,format="csr"))
    b=RatioInfluence(m,[q],[1.],.32)
    theta=np.array([.4,0,.6]);m.ensure_psd(theta)
    exact=model_se(m,theta,b,.95,probes=0)
    sim=model_se(m,theta,b,.95,probes=256,seed=91)
    assert sim['trace_method']=='Rademacher' and sim['probes']==256
    assert abs(sim['se']-exact['se'])<4*sim['numerical_se_mcse']
    assert sim==model_se(m,theta,b,.95,probes=256,seed=91)


def test_native_optional_covariance_adds_se_without_changing_points(tmp_path):
    from snipar.rdr_power.cli import main
    from snipar.rdr_reml_grm import build
    from test_rdr import check
    check(tmp_path,nclans=48)
    hbd=tmp_path/"hbd";hbd.write_text("id\tchrom\tstart_cm\tend_cm\n")
    grm=tmp_path/"grm.npz";build(tmp_path/"gen",tmp_path/"seg",tmp_path/"mask",hbd,grm)
    args=["--design",str(tmp_path/"out"),"--grm",str(grm),"--phenotypes",str(tmp_path/"ph"),
          "--covariates","age","--jackknife-groups","3"]
    def fit(name,more):
        main([*args,"--out",str(tmp_path/name),*more],joint12=True)
        with (tmp_path/(name+".estimates.tsv")).open() as f:
            rows={r["method"]:r for r in csv.DictReader(f,delimiter="\t")}
        return rows,json.loads((tmp_path/(name+".qc.json")).read_text())
    # Compare identical arithmetic paths bit-for-bit. The default pooled
    # path sums each family block as it streams, which changes summation order.
    old,oq=fit("old",["--materialize-scores"])
    new,nq=fit("updated",["--ibd-working-se","--ibd-se-probes","0"])
    streamed,sq=fit("automatic",[])
    for k in old:
        for field in old[k]:
            assert new[k][field]==old[k][field]
    assert oq["jackknife_h2"]==nq["jackknife_h2"]
    assert set(streamed)==set(old)
    for key in old:
        for field in ("h2","working_se","jackknife_se","lower_95","upper_95"):
            np.testing.assert_allclose(float(streamed[key][field]),float(new[key][field]),
                                       rtol=1.e-11,atol=1.e-11)
        np.testing.assert_allclose(sq["jackknife_h2"][key],nq["jackknife_h2"][key],
                                   rtol=1.e-11,atol=1.e-11)
    assert float(new["joint12"]["ibd_working_se"])>0
    assert float(new["joint12"]["ibd_working_se_mcse"])==0.
    qc=nq["working_component_diagnostics"]["ibd_working_covariance"]
    assert set(qc['components'])=={"ibd","sibship","residual"}


def test_combined_origin_converged_ibd_se_and_delete_groups(tmp_path):
    from snipar.rdr_power.cli import main
    from snipar.rdr_reml_grm import build
    from snipar.scripts.rdr import main as rdr
    from test_rdr import check

    check(tmp_path,nclans=48)
    hbd=tmp_path/"hbd";hbd.write_text("id\tchrom\tstart_cm\tend_cm\n")
    kin=tmp_path/"kin.npz";build(tmp_path/"gen",tmp_path/"seg",tmp_path/"mask",hbd,kin)
    design=tmp_path/"origin.sqlite"
    rdr(["design","--pedigree",str(tmp_path/"ped"),"--genotyped",str(tmp_path/"gen"),
         "--segments",str(tmp_path/"seg"),"--origins",str(tmp_path/"orig"),"--mask",str(tmp_path/"mask"),
         "--origin-policy","fallback","--origin-resolved","--out",str(design)])
    args=["--design",str(design),"--grm",str(kin),"--phenotypes",str(tmp_path/"ph"),
          "--covariates","age","--jackknife-groups","3","--converged-components","--origin-resolved"]
    results=[]
    for name,options in [("without",[]),("with",["--ibd-working-se","--ibd-se-probes","0"])]:
        main([*args,*options,"--out",str(tmp_path/name)],joint12=True)
        with (tmp_path/(name+".estimates.tsv")).open() as f:
            rows={r["method"]:r for r in csv.DictReader(f,delimiter="\t")}
        results.append((rows,json.loads((tmp_path/(name+".qc.json")).read_text())))
    (first,before),(second,after)=results
    assert before["weights"]==after["weights"]
    assert before["jackknife_h2"]==after["jackknife_h2"]
    assert before["jackknife_failures"]==after["jackknife_failures"]==[]
    for name in ["joint12","joint12_origin"]:
        assert all(second[name][field]==v for field,v in first[name].items())
        working=after["working_component_diagnostics"]["ibd_working_covariance"]["fits"][name]
        assert working["trace_method"]=="exact" and working["point_h2"]==float(second[name]["h2"])
        assert working["component_linearization"]=="pilot_fisher_operators_at_converged_component_points"
        assert float(second[name]["ibd_working_se"])==working["se"] and working["se"]>0
