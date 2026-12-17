"""Validate the iterated block likelihood against a dense error-contrast calculation."""
import numpy as np
import pytest
from scipy import linalg, optimize, sparse

from snipar.rdr_power.converged import BlockREML, fit_trios, trio_score_kernel
from snipar.rdr_power.sibship import SibshipDesign


def test_strict_reml_uses_observed_curvature_near_a_slow_root():
    class SlowLikelihood(BlockREML):
        n = 16
        rank = 1
        scale = 1.

        def state(self, theta, derivatives, *, curvature=False, return_kernel=False):
            diff = theta[0] - .5
            nll = diff**2
            if curvature:
                return (np.eye(1), "operator") if return_kernel else np.eye(1)
            if derivatives:
                # A poor average-information step contracts by only 1% here.
                return nll, np.array([-2*diff]), np.array([[200.]])
            return nll

    model = object.__new__(SlowLikelihood)
    fit = model.fit([.5003], ("a",), return_kernel=True)
    assert fit["iterations"] == 81 and fit["scaled_score"] < 1e-7
    assert fit["coefficients"]["a"] == .5 and fit["kernel"] == "operator"


def test_sibship_likelihood_scores_curvature_and_fixed_effects():
    rng = np.random.default_rng(7127)
    homes = [np.arange(2*i, 2*i+2) for i in range(70)]
    homes += [np.arange(140 + 3*i, 143 + 3*i) for i in range(8)]
    n = 167
    k = np.eye(n)
    for ix in homes:
        sharing = rng.uniform(.32,.69)
        k[np.ix_(ix,ix)] = sharing + np.eye(len(ix))*(1-sharing)
    ids = np.arange(n).astype(str)
    home = linalg.block_diag(*[np.ones((len(v),len(v))) for v in homes], np.eye(3))
    y = np.linalg.cholesky(.52*k + .09*home + .39*np.eye(n)) @ rng.normal(size=n)
    x = np.column_stack((np.ones(n), rng.normal(size=n), np.r_[np.zeros(n-3),np.ones(3)]))
    y += x @ np.array([5.,3.,2.])
    groups = SibshipDesign(ids, homes, sparse.csr_matrix(k)).groups
    model = BlockREML(groups, x, y)
    assert model.n == n-3 and model.rank == 2
    proj = linalg.null_space(x[:-3].T)
    yproj = proj.T @ y[:-3]
    kernels = [proj.T @ v[:-3,:-3] @ proj for v in [k,home,np.eye(n)]]
    theta = np.array([.4,.1,.5])
    def reference(t, derivatives=False):
        v = sum(a * u for a,u in zip(t,kernels))
        try:
            cf = linalg.cho_factor(v,lower=True)
        except linalg.LinAlgError:
            return np.inf
        p = linalg.cho_solve(cf,np.eye(len(v)))
        z = p @ yproj / np.sqrt(model.scale)
        if derivatives:
            d = np.stack(kernels)
            w = p @ d
            kd = np.asarray([u @ z for u in d])
            s = kd @ z - w.trace(axis1=1,axis2=2)
            ai = kd @ p @ kd.T
            curv = ai - .5*np.einsum('aij,bji->ab',w,w)
            return s,ai,curv
        return 2*np.log(cf[0].diagonal()).sum()+yproj @ z / np.sqrt(model.scale)
    loss,s,ai = model.state(theta,True)
    vs,vi,vcur = reference(theta,True)
    np.testing.assert_allclose([loss], [reference(theta)],atol=2e-10)
    np.testing.assert_allclose(s,vs,atol=2e-10)
    np.testing.assert_allclose(ai,vi,atol=2e-10)
    np.testing.assert_allclose(model.state(theta,True,curvature=True),vcur,atol=2e-10)
    fit = model.fit(theta,('a','h','e'), return_kernel=True)
    # The singleton exclusions and the globally redundant covariate must
    # also be reflected in the stored efficient operator.
    op = fit["kernel"]
    a = op.matrix.toarray() + op.basis @ op.correction @ op.basis.T
    estimated = np.array(list(fit["coefficients"].values()))
    local_v = sum(t*b for t,b in zip(estimated,kernels))
    p = proj @ np.linalg.solve(local_v, proj.T)
    response_kernels = [b[:-3,:-3] for b in (k,home,np.eye(n))]
    pk = np.stack([p @ b for b in response_kernels])
    gram = np.einsum("aij,bji->ab", pk, pk)
    expected = np.einsum("a,aij->ij", np.linalg.solve(gram, [1,0,0]), pk) @ p
    np.testing.assert_allclose(a[:-3,:-3], expected, atol=2e-12)
    np.testing.assert_allclose(a[-3:], 0, atol=2e-13)
    np.testing.assert_allclose(a @ x, 0, atol=3e-12)
    np.testing.assert_allclose([np.sum(a*b) for b in (k,home,np.eye(n))], [1,0,0], atol=4e-12)
    np.testing.assert_allclose(op.values(y), estimated[0], atol=1e-5)
    # The observed-Hessian differential reproduces the estimate by scale
    # equivariance, but its fixed-kernel trace sensitivities generally differ.
    observed = model.state(estimated/model.scale, True, curvature=True)/model.scale**2
    row_observed = np.linalg.solve(2*observed, [1,0,0])
    derivative = np.einsum("a,aij->ij", row_observed, pk) @ p
    np.testing.assert_allclose(y[:-3] @ derivative @ y[:-3], estimated[0], atol=1e-5)
    np.testing.assert_allclose([np.sum(derivative*b) for b in response_kernels],
                               row_observed @ gram, atol=2e-11)
    assert np.linalg.norm(row_observed @ gram - [1,0,0]) > 1e-3
    recomputed = model.score_kernel(estimated)
    np.testing.assert_allclose(recomputed.values(y), op.values(y), atol=5e-12)

    alt = optimize.minimize(reference,theta,method='Nelder-Mead',
                            options={'xatol':1e-9,'fatol':1e-10,'maxiter':3000})
    assert alt.success
    np.testing.assert_allclose(list(fit['coefficients'].values()),alt.x*model.scale,rtol=4e-4,atol=1e-5)
    assert fit['conditional_se_a']>0


def test_trio_reml_alignment_and_covariate_shift():
    rng = np.random.default_rng(818)
    n = 75
    ids = np.array([str(i) for i in range(n)])
    x = np.column_stack((np.ones(n),rng.normal(size=n)))
    y = rng.normal(size=n)
    kernels = [a @ a.T/22 for a in rng.normal(size=(3,n,22))]
    choose = rng.choice(n, 60, replace=False)
    kernels = [g[np.ix_(choose,choose)] for g in kernels]
    def fit(v,shuffled=None):
        sf = np.arange(len(ids)) if shuffled is None else shuffled
        return fit_trios(ids[sf],ids[choose],kernels,x[sf],v[sf],[.4,0,0,.6], return_kernel=True)
    one = fit(y)
    theta = np.fromiter(one["coefficients"].values(),dtype=float)
    op = one["kernel"]
    dense = op.matrix.toarray() + op.basis @ op.correction @ op.basis.T
    accelerated = fit_trios(ids, ids[choose], kernels, x, y, [.4, 0, 0, .6], return_kernel=True, dense=True)
    np.testing.assert_allclose(accelerated["kernel"].matrix.toarray(), dense, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(list(accelerated["coefficients"].values()), theta, rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(accelerated["conditional_se_a"], one["conditional_se_a"], rtol=1e-9)
    independent = trio_score_kernel(choose, kernels, x, theta).matrix.toarray()
    np.testing.assert_allclose(dense, independent, atol=1e-12)
    np.testing.assert_allclose(dense @ x, 0, atol=1e-12)
    np.testing.assert_allclose(op.values(y), theta[0], atol=2e-6)
    local = dense[np.ix_(choose,choose)]
    np.testing.assert_allclose([np.sum(local*k) for k in [*kernels,np.eye(len(choose))]],
                               [1,0,0,0], atol=2e-12)

    two = fit(y+6*x[:,1]+9,rng.permutation(n))
    assert one['people']==60 and one['fixed_effect_rank']==2
    np.testing.assert_allclose(list(one['coefficients'].values()),list(two['coefficients'].values()),
                               rtol=1e-8,atol=1e-8)


def test_no_component_when_fixed_effects_exhaust_subset():
    eye = np.eye(3)
    kernels = np.stack([eye,np.ones((3,3))])[:,None]
    with pytest.raises(ValueError,match='residual degrees'):
        BlockREML([(np.array([[0,1,2]]),kernels)],eye,np.arange(3.))


def test_joint12_converged_normal_entry_and_grouped_refits(tmp_path):
    import csv
    import json

    from snipar.rdr_power.cli import main
    from snipar.rdr_reml_grm import build
    from test_rdr import check

    check(tmp_path,nclans=48)
    hbd = tmp_path/'hbd'
    hbd.write_text('id\tchrom\tstart_cm\tend_cm\n')
    build(tmp_path/'gen',tmp_path/'seg',tmp_path/'mask',hbd,tmp_path/'grm.npz')
    args = ['--design',str(tmp_path/'out'),'--grm',str(tmp_path/'grm.npz'),
            '--phenotypes',str(tmp_path/'ph'),'--covariates','age','--jackknife-groups','3']
    main([*args,'--one-step','--out',str(tmp_path/'pilot')],joint12=True)
    main([*args,'--converged-components','--out',str(tmp_path/'iterated')],joint12=True)
    def read(name):
        with (tmp_path/f'{name}.estimates.tsv').open() as f:
            return {r['method']: r for r in csv.DictReader(f,delimiter='\t')}
    pilot,run = read('pilot'),read('iterated')
    qc = json.loads((tmp_path/'iterated.qc.json').read_text())
    audit = qc['working_component_diagnostics']['converged_components']
    assert all(v['fixed_effect_rank']==2 for v in audit['fits'].values())
    assert qc['jackknife_failures']==[] and 'existing_no_simple_he' in run
    assert abs(float(pilot['joint12']['h2']) - audit['one_step_h2_at_same_weights']['joint12']) < 1e-11
    assert set(qc['weights']['existing_no_simple_he'])=={'rdr_fisher','sibship_fisher'}
    assert set(qc['weights']['existing_no_sibling_he'])=={'rdr_fisher','sibship_fisher','trio_rdr'}
    for key in ['joint12','existing','existing_no_simple_he','joint12_no_simple_he','joint12_no_sibling_he']:
        assert np.isfinite(float(run[key]['working_se']))
        estimates = qc['jackknife_h2'][key]
        assert len(estimates)==3
        assert np.isclose(float(run[key]['jackknife_se']),np.std(estimates)*np.sqrt(2))


def test_dense_block_scores_for_two_targets_and_trial_factor_reuse():
    from snipar.rdr_power.dense_reml import DenseBlockREML

    rng = np.random.default_rng(199)
    n = 90
    x = np.column_stack((np.ones(n), rng.normal(size=n)))
    y = rng.normal(size=n)
    ka, kb = (rng.normal(size=(n, 30)) for _ in range(2))
    kernels = np.stack([ka @ ka.T/30, kb @ kb.T/30, np.eye(n)])
    group = [(np.arange(n)[None, :], kernels[:, None])]
    baseline = BlockREML(group, x, y)
    fast = DenseBlockREML(group, x, y)
    theta = np.array([.25,.15,.6])
    nll = fast.state(theta,False)
    factor = fast.factor
    assert fast.state(theta.copy(),False)==nll and fast.factor is factor
    for a,b in zip(fast.state(theta,True),baseline.state(theta,True),strict=True):
        np.testing.assert_allclose(a,b,rtol=1e-12,atol=1e-11)
    np.testing.assert_allclose(fast.state(theta,True,curvature=True),
                               baseline.state(theta,True,curvature=True),rtol=1e-12,atol=1e-11)
    for index,operator in enumerate(fast.operators([0,1])):
        axes = [index,*[j for j in range(3) if j!=index]]
        ordinary = BlockREML([(group[0][0],kernels[axes,None])],x,y)
        score = ordinary.score_kernel(theta[axes]*ordinary.scale)
        expected = score.matrix.toarray()+score.basis @ score.correction @ score.basis.T
        np.testing.assert_allclose(operator,expected,rtol=1e-10,atol=1e-12)
        np.testing.assert_allclose(np.einsum("ij,aij->a",operator,kernels),np.eye(3)[index],atol=1e-12)
    with pytest.raises(np.linalg.LinAlgError):
        fast.state(-theta,False)
    assert fast.state(theta,False)==nll


def test_converged_kernels_cross_covariance(tmp_path):
    """Check the streamed and explicit covariance against a dense calculation."""
    import json

    from snipar import rdr
    from snipar.rdr_power import cli
    from snipar.rdr_power.contrast import sibling_basis
    from snipar.rdr_reml_grm import load
    from test_rdr_pooled_stream import design_at

    design = design_at(tmp_path)
    flags = ["--design", str(design.out), "--phenotypes", str(tmp_path/"ph"), "--covariates", "age",
             "--contrast-solver", "exact", "--jackknife-groups", "0"]
    def run(name, *extra):
        cli.main([*flags, "--out", str(tmp_path/name), *extra], joint12=True)
        return json.loads((tmp_path/(name+".qc.json")).read_text())

    qc = run("stream", "--converged-kernels")
    auto = run("nine", "--converged-nine")
    assert auto["joint12_estimator"] == "converged9"
    assert auto["joint12_component_count"] == 9
    labels = list(qc["weights"]["joint12"])
    keep = [i for i, name in enumerate(labels) if name not in {"within", "trio_rdr"}]
    assert set(auto["weights"]["joint12"]) == {labels[j] for j in keep}
    assert auto["components"] == pytest.approx(qc["components"])
    assert auto["h_pilot"] == qc["h_pilot"]
    assert auto["sharing_test"] == qc["sharing_test"]
    assert {"within", "trio_rdr"} <= set(auto["component_summary"]["labels"])
    assert set(auto["working_information"]["baseline_components"]) == {
        "rdr_fisher", "within_sum", "sibship_fisher"}
    # Independent generalized least squares on the retained full-fit Gram.
    trace = np.array(qc["component_summary"]["standardized_trace_gram"])
    idx = [qc["component_summary"]["labels"].index(labels[j]) for j in keep]
    a = np.eye(len(trace))[idx]
    a[:, -1] = -qc["h_pilot"]
    w = np.linalg.solve(a @ trace @ a.T, np.ones(9))
    w /= w.sum()
    assert auto["weights"]["joint12"] == pytest.approx(
        dict(zip([labels[i] for i in keep], w)), abs=1e-8)
    explicit = run("nine-explicit", "--converged-nine", "--materialize-scores", "--grm", str(tmp_path/"king.npz"))
    assert auto["weights"]["joint12"] == pytest.approx(explicit["weights"]["joint12"], abs=1e-9)
    old = run("default")
    forced = run("one", "--one-step")
    for key in ("components", "weights", "sharing_test", "component_summary"):
        assert old[key] == forced[key]
    assert old["joint12_component_count"] == 11
    assert "converged_components" not in old["working_component_diagnostics"]
    for incompatible in ("--one-step", "--converged-kernels", "--converged-components", "--origin-resolved"):
        with pytest.raises(SystemExit):
            run("invalid", "--converged-nine", incompatible)
    assert old["joint12_estimator"] == "one_step"
    assert len(old["weights"]["joint12"]) == len(labels) == 11
    with pytest.raises(SystemExit):
        run("both", "--one-step", "--converged-kernels")
    detail = qc["working_component_diagnostics"]["converged_components"]
    assert detail["working_influences"] == "expected Fisher at converged REML fits"
    assert qc["component_summary"]["model"] == "sibship"
    pooled = set(qc["weights"]["joint12"])
    assert {"trio_rdr", "rdr_fisher", "within", "within_sum"} <= pooled
    assert set(qc["weights"]["joint12_no_trio_he"]) == pooled - {"trio_rdr"}
    assert set(qc["weights"]["joint12_no_sibling_he"]) == pooled - {"within", "within_sum"}
    assert set(qc["weights"]["joint12_no_simple_he"]) == pooled - {"within", "within_sum", "trio_rdr"}
    direct = run("explicit", "--converged-kernels", "--materialize-scores", "--grm", str(tmp_path/"king.npz"))
    for key in ("standardized_trace_gram", "covariance"):
        np.testing.assert_allclose(qc["component_summary"][key], direct["component_summary"][key], atol=1e-9)
    assert qc["weights"]["joint12"] == pytest.approx(direct["weights"]["joint12"], abs=1e-9)
    previous = run("old", "--converged-components")
    assert previous["working_component_diagnostics"]["converged_components"]["working_influences"] == "pilot Fisher kernels"
    for name in ("rdr_fisher", "sibship_fisher"):
        assert abs(previous["components"][name]-qc["components"][name]) < 2e-4
    assert not np.allclose(qc["component_summary"]["covariance"], previous["component_summary"]["covariance"])
    with pytest.raises(SystemExit):
        run("conflict", "--converged-kernels", "--ibd-working-weights")

    des = rdr.load_design(design.out)
    _, fam = cli.read_edges(design.out, des, stream=True)
    y, x = rdr.phenotypes(des, tmp_path/"ph", "y", ["age"])
    ids = np.array(des.ids)
    n = len(y)
    assert np.isfinite(y).all() and np.isfinite(x).all()
    x = np.column_stack([np.ones(n), x])
    trios = cli.read_trios(None, des)
    t = np.array([list(ids).index(person) for person in trios["ids"]])
    kin, order = load(tmp_path/"king.npz")
    rows = np.array([list(order).index(person) for person in ids])
    r = kin[rows][:, rows].toarray()
    h = (fam[:, None] == fam).astype(float)
    v = (1-qc["rho"])*np.eye(n) + qc["rho"]*h
    def fisher(kernels, theta, fixed):
        cov = sum(a*k for a,k in zip(theta, kernels))
        w = np.linalg.inv(cov)
        wx = w @ fixed
        p = w - wx @ np.linalg.pinv(fixed.T @ wx) @ wx.T
        pkp = p @ kernels @ p
        gram = np.einsum("aij,bji->ab", pkp, kernels)
        return np.einsum("a,aij->ij", np.linalg.inv(gram)[0], pkp)
    ops = []
    def put(idx, matrix):
        a = np.zeros_like(v)
        a[np.ix_(idx,idx)] = matrix
        ops.append(a)
    trio = np.stack([trios[key].toarray() for key in ("R","B","C")] + [np.eye(len(t))])
    params = detail["fits"]["rdr_fisher"]["coefficients"]
    put(t, fisher(trio, [params[k] for k in ("a","b","c","e")], x[t]))
    members = np.flatnonzero(h.sum(1)>1)
    family = np.stack([k[np.ix_(members,members)] for k in [r*h, h, np.eye(n)]])
    params = detail["fits"]["sibship_fisher"]["coefficients"]
    put(members, fisher(family, [params[k] for k in ("a","h","e")], x[members]))
    basis = sibling_basis(fam).toarray()
    z = linalg.null_space((basis @ x).T).T @ basis
    params = qc["working_component_diagnostics"]["contrast_reml"]
    contrast = np.stack([z @ r @ z.T, np.eye(len(z))])
    ops.append(z.T @ fisher(contrast, [params["a"], params["e"]], np.zeros((len(z),0))) @ z)
    ops.append((np.eye(n)-x @ np.linalg.pinv(x))/n)
    opv = np.stack(ops) @ v
    expected = np.einsum("aij,bji->ab", opv, opv)
    bank = qc["component_summary"]
    ix = [bank["labels"].index(k) for k in ("rdr_fisher", "sibship_fisher", "contrast_reml")]+[-1]
    np.testing.assert_allclose(np.asarray(bank["standardized_trace_gram"])[np.ix_(ix,ix)], expected, atol=2e-9)

def test_converged_nine_fit_is_atomic_when_trio_reml_fails(tmp_path, monkeypatch):
    import json
    from snipar.rdr_power import cli
    from test_rdr_pooled_stream import design_at

    design = design_at(tmp_path)
    args = ["--design", str(design.out), "--phenotypes", str(tmp_path/"ph"),
            "--covariates", "age", "--jackknife-groups", "0"]
    def fail(*args, **kwargs):
        raise ValueError("singular trio likelihood")
    monkeypatch.setattr(cli.TrioDesign, "fit", fail)
    def run(name, *extra):
        cli.main([*args, "--out", str(tmp_path/name), *extra], joint12=True)
        return json.loads((tmp_path/(name+".qc.json")).read_text())
    qc = run("fallback", "--converged-nine")
    assert qc["joint12_estimator"] == "one_step"
    assert qc["working_component_diagnostics"]["converged9_fallback"] == "singular trio likelihood"
    prior = run("pilot", "--one-step")
    for key in ["weights", "components", "component_summary", "sharing_test"]:
        assert qc[key] == prior[key]
    with pytest.raises(ValueError, match="singular trio likelihood"):
        run("strict", "--converged-kernels")
