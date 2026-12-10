"""Fitted-covariance GLS for an overlapping bank of segregation estimators."""
import csv
import json

import numpy as np
import pytest
from scipy import sparse

from snipar.rdr_power.ibd_weights import bank_traces, fit_weights
from snipar.rdr_power.quadratic import Quadratic, gram_terms
from snipar.rdr_power.working_ibd import IBDCovariance


def test_exact_joint_covariance_with_overlap_covariates_and_dependent_scores():
    rng = np.random.default_rng(259)
    n = 42
    family = np.repeat(np.arange(14), 3)
    x = np.column_stack((np.ones(n), rng.normal(size=n)))
    latent = rng.normal(size=(n, 36))
    k = latent @ latent.T / 36
    m = IBDCovariance(sparse.csr_matrix(k), family, x)
    theta = np.array([.45, .18, .5])
    v = theta[0]*k + theta[1]*m.family_kernel.toarray() + theta[2]*np.eye(n)
    p = np.eye(n) - x @ np.linalg.pinv(x)
    a = rng.normal(size=(n,n))
    a = (a+a.T)/80
    u = rng.normal(size=(n,2))
    c = np.array([[.015,.008],[.008,-.003]])
    first = Quadratic(sparse.csr_matrix(a), u, c)
    second = Quadratic(sparse.diags(rng.normal(size=n)/n, format="csr"))
    scores = [first, second, first]
    truth = [p@(a+u@c@u.T)@p, p@second.matrix.toarray()@p]
    truth.extend([truth[0], p/n])
    ref = np.array([[np.trace(i@v@j@v) for i in truth] for j in truth])
    g = gram_terms(scores,family,x)
    traces, samples, diag = bank_traces(m, theta, scores, g)
    np.testing.assert_allclose(traces, ref, atol=1e-12)
    assert diag["trace_method"] == "exact" and samples is None
    values = np.array([.62,.15,.62])
    d = np.array([1.,-.4,1.])
    w, h, se, info = fit_weights(traces, samples, values, [0,1,2], .41, d, .93)
    np.testing.assert_allclose(w@d, 1)
    assert info["covariance_rank"] == 2
    refw, refh, refse, _ = fit_weights(ref,None,values,[0,1],.41,d,.93)
    np.testing.assert_allclose([w[0]+w[2],w[1]],refw)
    np.testing.assert_allclose([h,se],[refh,refse])
    b = sum(wi*ai for wi,ai in zip(w,truth)) - h*p/n
    np.testing.assert_allclose(se, np.sqrt(2*np.trace(b@v@b@v))/.93)


def test_probed_covariance_and_numerical_uncertainty():
    rng = np.random.default_rng(1025)
    n = 402
    family = np.repeat(np.arange(n//2), 2)
    x = np.column_stack((np.ones(n),rng.normal(size=n)))
    k = sparse.diags([np.full(n-1,.22), np.ones(n), np.full(n-1,.22)],[-1,0,1],format="csr")
    model = IBDCovariance(k,family,x)
    scores = [Quadratic(sparse.diags(rng.normal(size=n)/n,format="csr")),
              Quadratic(sparse.diags([np.full(n-1,.3/n)]*2,[-1,1],format="csr"))]
    theta = np.array([.48,.2,.32])
    g = gram_terms(scores,family,x)
    exact,_,_ = bank_traces(model,theta,scores,g,probes=0)
    tr,samples,engine = bank_traces(model,theta,scores,g,probes=256)
    assert engine["probes"] == 256
    err = samples.std(axis=0,ddof=1)/np.sqrt(len(samples))
    assert np.all(abs(tr-exact)<4.5*err)
    w,h,se,diag = fit_weights(tr,samples,np.array([.31,.53]),[0,1],.4,np.ones(2),1.)
    gold = fit_weights(exact,None,np.array([.31,.53]),[0,1],.4,np.ones(2),1.)
    assert abs(gold[2]-se) < 4.5*diag["numerical_se_mcse"]
    assert np.isfinite(diag["half_probe_h2_difference"])


@pytest.mark.parametrize("origin", [False, True])
def test_converged_weights_cli_refits_and_preserves_output(tmp_path, origin):
    from snipar.rdr_power.cli import main
    from snipar.rdr_reml_grm import build
    from test_rdr import check
    check(tmp_path,nclans=48)
    hbd=tmp_path/"hbd"
    hbd.write_text("id\tchrom\tstart_cm\tend_cm\n")
    kin=tmp_path/"grm.npz"
    build(tmp_path/"gen",tmp_path/"seg",tmp_path/"mask",hbd,kin)
    design = tmp_path/"out"
    if origin:
        from snipar.scripts.rdr import main as rdr
        design = tmp_path/"origin.sqlite"
        rdr(["design","--pedigree",str(tmp_path/"ped"),"--genotyped",str(tmp_path/"gen"),
             "--segments",str(tmp_path/"seg"),"--origins",str(tmp_path/"orig"),"--mask",str(tmp_path/"mask"),
             "--origin-policy","fallback","--origin-resolved","--out",str(design)])
    args=["--design",str(design),"--grm",str(kin),"--phenotypes",str(tmp_path/"ph"),
          "--covariates","age","--jackknife-groups","3"]
    if origin:
        args.append("--origin-resolved")
    main([*args,"--ibd-working-weights","--out",str(tmp_path/"weighted")],joint12=True)
    main([*args,"--converged-components","--out",str(tmp_path/"legacy")],joint12=True)
    qc=json.loads((tmp_path/"weighted.qc.json").read_text())
    old=json.loads((tmp_path/"legacy.qc.json").read_text())
    if not origin:
        main([*args,"--ibd-working-weights","--dense-ibd-budget-mib","32",
              "--out",str(tmp_path/"dense")],joint12=True)
        dense=json.loads((tmp_path/"dense.qc.json").read_text())
        assert dense["jackknife_group_sizes"] == qc["jackknife_group_sizes"]
        for name in qc["jackknife_h2"]:
            np.testing.assert_allclose(dense["jackknife_h2"][name], qc["jackknife_h2"][name], rtol=1e-8, atol=1e-10)
    for name, value in qc["components"].items():
        # The fitted-kernel variant solves the two local likelihoods to a
        # tighter score tolerance than the legacy point-only option.
        assert value == pytest.approx(old["components"][name], abs=1e-4)
    weights = qc["weights"]["joint12"]
    assert set(weights) == set(old["weights"]["joint12"])
    assert any(abs(w-old["weights"]["joint12"][k]) > 1e-5 for k,w in weights.items())
    diag=qc["working_component_diagnostics"]["ibd_working_weights"]
    assert diag["fits"]["joint12"]["normalization"] == pytest.approx(1.)
    assert diag["component_linearization"] == "expected Fisher at converged REML fits"
    assert not qc["jackknife_failures"] and len(qc["jackknife_h2"]["joint12"])==3
    if origin:
        assert diag["fits"]["joint12_origin"]["normalization"] == pytest.approx(1.)
        assert len(qc["jackknife_h2"]["joint12_origin"]) == 3
    with (tmp_path/"weighted.estimates.tsv").open() as stream:
        row=next(r for r in csv.DictReader(stream,delimiter="\t") if r["method"]=="joint12")
    assert float(row["ibd_working_se"]) == float(row["working_se"]) > 0
    assert float(row["jackknife_se"]) > 0


def test_duo_only_bank_without_any_likelihood_component():
    from snipar.rdr_power.cli import estimate
    rng = np.random.default_rng(40327)
    n=55
    ids = np.array([str(i) for i in range(n)])
    z = rng.normal(size=(n,65))
    k = z@z.T/z.shape[1]
    left,right = np.triu_indices(n,k=1)
    r = k[left,right]
    data = dict(ids=ids, i=left, j=right, chan=np.full(len(left),4), q=.3*r, r=r,
                sib=np.empty((0,4)), singleton_parent_design=True)
    grm = sparse.csr_matrix(k), dict(zip(ids,range(n)))
    estimates,qc = estimate(None,data,ids,None,ids,rng.normal(size=n),np.empty((n,0)),
                            [.4,.1,.5],[.4,0,0,.6],grm,joint12=True,ibd_working_weights=True)
    assert estimates["joint12"]["weights"] == {"duo_duo":1.0}
    detail = qc["working_component_diagnostics"]
    assert detail["converged_components"]["fits"] == {}
    assert detail["ibd_working_weights"]["components"]["sibship"] == 0


def test_near_redundant_scores_at_null_fit_have_bounded_weights():
    # Two nearly identical numerator scores under a null additive phenotype.
    # Their difference is below the estimator's relative eigenvalue cutoff.
    rng = np.random.default_rng(91348)
    n = 78
    family = np.arange(n)
    model = IBDCovariance(sparse.eye(n,format="csr"),family,np.ones((n,1)))
    interest = rng.normal(size=n)
    jitter = rng.normal(size=n)
    scores = [Quadratic(sparse.diags(z/n,format="csr"))
              for z in [interest,interest+1e-7*jitter,jitter]]
    g = gram_terms(scores,family)
    traces,samples,meta = bank_traces(model,np.array([0.,0.,1.]),scores,g,16)
    assert meta["trace_method"]=="exact" and samples is None
    w,h,se,diag = fit_weights(traces,None,np.array([.03,.03000001,-.02]),[0,1,2],0.,np.ones(3),1.)
    assert diag["covariance_rank"] == 2 and np.linalg.norm(w) < 2
    assert abs(w[1]-w[0]) < 1e-6 and se>0


def test_dense_bank_preserves_probe_order_and_sparse_fallback(monkeypatch):
    n = 409
    rng = np.random.default_rng(805)
    u = rng.normal(size=(n, 8))
    kin = sparse.csr_matrix(u @ u.T / 32 + np.eye(n))
    family = np.arange(n) // 2
    x = np.column_stack((np.ones(n), rng.normal(size=n)))
    model = IBDCovariance(kin, family, x)
    scores = [Quadratic(sparse.diags(rng.normal(size=n) / n, format="csr")) for _ in range(3)]
    g = gram_terms(scores, family, x)
    args = model, [.48,.2,.32], scores, g, 35, 87131
    stock = bank_traces(*args)
    toarray = sparse.csr_matrix.toarray
    calls = []

    def converted(matrix, *args, **kwargs):
        calls.append(matrix.shape)
        return toarray(matrix, *args, **kwargs)

    monkeypatch.setattr(sparse.csr_matrix, "toarray", converted)
    accepted = bank_traces(*args, dense_budget_bytes=2**25)
    assert (n, n) in calls
    assert accepted[2] == stock[2]
    for k in (0, 1):
        np.testing.assert_allclose(accepted[k], stock[k], rtol=1e-10, atol=1e-14)

    def no_memory(*args, **kwargs):
        raise MemoryError

    monkeypatch.setattr(sparse.csr_matrix, "toarray", no_memory)
    for cap in (1, 2**25):
        again = bank_traces(*args, dense_budget_bytes=cap)
        np.testing.assert_array_equal(again[0], stock[0])
        np.testing.assert_array_equal(again[1], stock[1])
