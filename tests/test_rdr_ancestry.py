"""Paired working uncertainty, ancestry coding and pooled CLI regression tests."""
import csv
import gzip
import json

import numpy as np
import pytest

from snipar.rdr_power import cli
from snipar import rdr_ancestry as anc
from snipar.rdr_ancestry_input import read_groups
from test_rdr_pooled_stream import design_at


def test_dense_moments_and_slope():
    rng = np.random.default_rng(5992)
    n = 168
    home = np.arange(n)//2
    blocks = home//2
    q = np.ones((n,1))/np.sqrt(n)
    x = rng.dirichlet([1,2,3], n)[:, :2]
    y = rng.normal(size=n)+x @ [2,1]
    y = (y-y.mean())/y.std()
    scores = dict(x=x, axes=['A','B'], baseline='C', format='iid',
                  **{k: np.full_like(x, np.nan) for k in ['p1','p2','t1']})
    rho = .38
    omega = (1-rho)*np.eye(n)+rho*(home[:,None]==home)
    M = np.eye(n)-q@q.T
    K = rng.normal(size=(n,n))/n**1.5
    K = M @ ((K+K.T)/2) @ M
    P = M/n
    gram = np.array([[np.trace(a@omega@b@omega) for a in [K,P]] for b in [K,P]])
    out = anc.adjust(scores, y, q, home, blocks, K.__matmul__, gram, rho)
    D = np.eye(n)-.5*(home[:,None]==home)
    F = D@x@np.linalg.inv(x.T@D@x)
    np.testing.assert_allclose(out['slope'], F.T@y)
    X = M@x
    H = X@F.T
    residual = (M-H).T@K@(M-H)
    add = H.T@P@H
    adjusted = residual+add
    J = np.stack([K,adjusted,adjusted-K,add,residual])
    h = np.array([y@j@y-np.trace((j-base)@omega) for j,base in zip(J,[K,K,0,0,K])])
    np.testing.assert_allclose([out[s] for s in out['paired_labels']], h)
    R = J-h[:,None,None]*P
    u = R@(H@y)
    expected = 2*np.einsum('aij,bji->ab',R@omega,R@omega)+4*u@omega@u.T
    np.testing.assert_allclose(out['paired_covariance'], expected, atol=1e-12)
    assert out['change_se'] == pytest.approx(np.sqrt(expected[2,2]))


def test_predicted_group_means():
    # Work directly with individual predictions, giving the three groups
    # weights of 1/6, 2/6 and 3/6. Check the trace via the averaging matrix.
    x = np.array([[2, 1], [2, 3], [0, 4], [6, 1], [2, 8], [6, 3]], float)
    g = np.array([0, 2, 1, 1, 2, 2])
    delta = np.array([.2, -.3])
    cov = np.array([[.004, .001], [.001, .002]])
    out = anc._group_means(x, g, delta, cov)
    y = x @ delta
    mu = np.array([y[g == k].mean() for k in g])
    averaging = (g[:, None] == g) / np.bincount(g)[g, None]
    M = averaging - 1 / len(g)
    noise = np.trace(M @ x @ cov @ x.T @ M.T) / len(g)
    assert out['plugin_fraction'] == pytest.approx(mu.var())
    assert out['noise_fraction'] == pytest.approx(noise)
    assert out['predicted_between_fraction'] == pytest.approx(mu.var() - noise)
    assert 0 <= out['conditional_lower95'] < mu.var() < out['conditional_upper95']
    # A change in score units and signs cannot change the predicted variance.
    R = np.array([[1., -3.], [2., .25]])
    inv = np.linalg.inv(R)
    other = anc._group_means(x @ R + [8, -2], g, inv @ delta, inv @ cov @ inv.T)
    assert other == pytest.approx(out)
    null = anc._group_means(x, g, np.zeros(2), cov)
    assert null['predicted_between_fraction'] < 0
    assert null['conditional_lower95'] == 0 < null['conditional_upper95']


def test_group_roster(tmp_path):
    path = tmp_path/'groups.gz'
    ids = ['03', '01', '02']
    with gzip.open(path, 'wt') as f:
        f.write('#IID GROUP\n01 A\n02 0\n04 NA\n03 A\n')
    np.testing.assert_array_equal(read_groups(path, ids), [0, 0, 1])
    for table, message in [
        ('id value\n01 A', 'column'),
        ('id group\n01 A\n01 A', 'Duplicate'),
        ('id group\n01 A\n02 B', 'one label'),
        ('id group\n01 A\n02 B\n03 NA', 'one label'),
        ('id group\n01 A\n02 A\n03 A\n04 B', 'at least two')]:
        with gzip.open(path, 'wt') as f:
            f.write(table)
        with pytest.raises(ValueError, match=message):
            read_groups(path, ids)


def test_weak_design():
    n = 80
    h = np.arange(n)//2
    x = np.full((n,1), .3)
    scores = dict(x=x, **{k:np.full_like(x,np.nan) for k in ['p1','p2','t1']})
    args = scores, np.arange(n,dtype=float), np.ones((n,1))/np.sqrt(n), h, h
    with pytest.raises(ValueError, match="Insufficient"):
        anc._regression(*args)
    x[:2,0] = [.29,.31]
    with pytest.raises(ValueError, match="single pedigree"):
        anc._regression(*args)


def test_cli_native_global_and_pc(tmp_path):
    a = design_at(tmp_path)
    rng = np.random.default_rng(5829)
    with a.pedigree.open() as f:
        ped = list(csv.DictReader(f,delimiter='\t'))
    global_file = tmp_path/'global.tsv'
    native = tmp_path/'scores.tsv.gz'
    scored = {}
    with gzip.open(native, 'wt') as f:
        w = csv.writer(f, delimiter='\t',lineterminator='\n')
        w.writerow(['family','child','parent1','parent2','y']+
                   [k+'_'+j for k in ('x','p1','p2','t1') for j in 'ABC'])
        for r in reversed(ped):
            name, c = r['family_id'],r['child_id']
            p1,p2 = r['father_id'],r['mother_id']
            count = [0,1,2,1,2,0][int(name[-1])]
            if not count:
                p1 = ''
            if count < 2:
                p2 = ''
            gametes = rng.dirichlet([3,4,2],2)/2
            x = gametes.sum(axis=0)
            scored[c] = x
            parent = lambda k: scored.setdefault(k,rng.dirichlet([3,4,2])) if k else ['']*3
            w.writerow([name,c,p1,p2,'999',*x,*parent(p1),*parent(p2),
                        *(gametes[0] if count==1 else ['']*3)])
    with global_file.open('w') as f:
        f.write('IID A B C\n')
        for i,v in scored.items():
            print(i,*v,file=f)

    def run(*args):
        cli.main(['--design',str(a.out),'--phenotypes',str(tmp_path/'ph'),'--covariates','age',
                  '--out',str(tmp_path/'fit'),*map(str,args)],joint12=True)
        return json.loads((tmp_path/'fit.qc.json').read_text())

    raw = run()
    full = run('--ancestry-proportions',native,'--ancestry-pedigree',a.pedigree)
    assert full['weights']==raw['weights'] and full['sharing_test']==raw['sharing_test']
    check = full['ancestry']
    assert check['children']==dict(trio=36, duo=54, siblings=72, unused_for_slope=0)
    assert check['adjusted']==pytest.approx(check['residual_part']+check['restored'])
    assert check['change']==pytest.approx(check['plugin']-check['noise']-check['raw'])
    different = run('--ancestry-scores',native,'--ancestry-baseline','A')['ancestry']
    assert different['axes']==['B','C']
    np.testing.assert_allclose(check['paired_covariance'], different['paired_covariance'],atol=1e-10)
    assert different['adjusted']==pytest.approx(check['adjusted'])
    a0,b0 = check['slope']
    np.testing.assert_allclose(different['slope'], [b0-a0,-a0])
    plain = run('--ancestry-proportions',global_file,'--ancestry-pedigree',a.pedigree)['ancestry']
    assert plain['children']==dict(trio=36, duo=0, siblings=108, unused_for_slope=18)
    simple = run('--ancestry-proportions',global_file)['ancestry']
    assert simple['children']['siblings']==108 and simple['n']==check['n']
    assert simple['children']==plain['children']
    assert simple['adjusted']==pytest.approx(plain['adjusted'])
    pc = tmp_path/'axes.tsv'
    with pc.open('w') as f:
        f.write('IID PC1 PC2\n')
        for i,(x,z,_) in scored.items():
            print(i,2*x+z-.73,x-3*z+.11,file=f)
    pcs = run('--pc-scores',pc)['ancestry']
    for key in ('adjusted','adjusted_se','change','change_se'):
        assert pcs[key]==pytest.approx(simple[key])
    with (tmp_path/'fit.ancestry.tsv').open() as f:
        rows = list(csv.DictReader(f,delimiter='\t'))
        assert len(rows)==7 and float(rows[1]['estimate'])==pcs['adjusted']
    groups = tmp_path/'groups.tsv'
    with groups.open('w') as f:
        f.write('id\tgroup\n')
        for i, name in enumerate(reversed(scored)):
            print(name, i % 3, sep='\t', file=f)
    with pytest.raises(SystemExit):
        run('--ancestry-groups',groups)
    original = (tmp_path/'fit.ancestry.tsv').read_bytes()
    grouped = run('--pc-scores',pc,'--ancestry-groups',groups)['ancestry']
    summary = grouped.pop('group_means')
    assert grouped == pcs
    assert original == (tmp_path/'fit.ancestry.tsv').read_bytes()
    assert summary['groups'] == 3 and summary['n'] == pcs['n']
    with (tmp_path/'fit.group_means.tsv').open() as f:
        row, = csv.DictReader(f, delimiter='\t')
        assert {k: float(v) for k,v in row.items()} == summary
    fractions = run('--ancestry-proportions',global_file,'--ancestry-groups',groups)['ancestry']
    assert fractions['group_means'] == pytest.approx(summary)
    with pytest.raises(SystemExit):
        run('--pc-scores',pc,'--ancestry-baseline','A')
    with pytest.raises(SystemExit):
        run('--ancestry-proportions',global_file,'--contrast-solver','lanczos')
