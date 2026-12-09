"""Validate the iterated block likelihood against a dense error-contrast calculation."""
import numpy as np
import pytest
from scipy import linalg, optimize, sparse

from snipar.rdr_power.converged import BlockREML, fit_trios
from snipar.rdr_power.sibship import SibshipDesign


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
    fit = model.fit(theta,('a','h','e'))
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
        return fit_trios(ids[sf],ids[choose],kernels,x[sf],v[sf],[.4,0,0,.6])
    one = fit(y)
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
    main([*args,'--out',str(tmp_path/'pilot')],joint12=True)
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
