import json

import numpy as np
import pytest
from scipy import sparse
from snipar.rdr_power.principal_kinship import CertifiedKinship
from snipar.rdr_power.working_ibd import IBDCovariance


def test_bound_to_owned_source_and_distinct_principal_rows(monkeypatch):
    k = sparse.diags((.2*np.ones(5), np.ones(6), .2*np.ones(5)), (-1,0,1), format='csr')
    ids = ['a','b','c','d','e','f']
    lookup = dict(zip(ids, range(len(ids))))
    source = CertifiedKinship.prepare(k, lookup, ids[::-1], 4096)
    assert source is not None and 0 < source.lower_bound < 1e-4
    expect = k[[0,2,1]][:,[0,2,1]].toarray()
    k.data[:] = -4
    np.testing.assert_array_equal(source.principal(['a','c','b']).toarray(), expect)
    source.principal(['a','c','b']).data[:] = 5
    np.testing.assert_array_equal(source.principal(['a','c','b']).toarray(), expect)
    for bad in [['g'], ['a','a']]:
        with pytest.raises(ValueError, match='distinct rows'):
            source.principal(bad)
    calls=[]
    monkeypatch.setattr(IBDCovariance, 'ensure_psd', lambda self, theta: calls.append(theta))
    monkeypatch.setattr(IBDCovariance, 'fit', lambda self,y: np.array([-.1,.1,1.]))
    source.fitted(['a','c','b'], ['a','c','c'], np.ones((3,1)), np.array([2.,1.,4.]))
    assert len(calls)==1


@pytest.mark.parametrize('k, budget', [
    (np.eye(3),8),
    (np.ones((3,3)),500),
    (np.diag([1.,1.,-1.]),500),
    (np.array([[1.,1.,0.],[0.,1.,0.],[0.,0.,1.]]),500),
])
def test_unsuitable_parent_keeps_existing_check(k,budget):
    assert CertifiedKinship.prepare(sparse.csr_matrix(k),{'a':0,'b':1,'c':2},['a','b','c'],budget) is None


@pytest.mark.parametrize('mode',['--ibd-working-weights','--ibd-working-se'])
def test_joint12_entrypoint_matches_native_on_each_roster(tmp_path, mode, monkeypatch):
    from snipar.rdr_power.cli import main
    from snipar.rdr_reml_grm import build
    from test_rdr import check
    check(tmp_path,nclans=48)
    hbd=tmp_path/'hbd';hbd.write_text('id\tchrom\tstart_cm\tend_cm\n')
    grm=tmp_path/'grm.npz';build(tmp_path/'gen',tmp_path/'seg',tmp_path/'mask',hbd,grm)
    args=['--design',str(tmp_path/'out'),'--grm',str(grm),'--phenotypes',str(tmp_path/'ph'),
          '--covariates','age','--jackknife-groups','3','--save-jackknife-components',mode]
    def fit(label,more):
        prefix=tmp_path/label
        main([*args,*more,'--out',str(prefix)],joint12=True)
        return ((tmp_path/(label+'.estimates.tsv')).read_bytes(),
                json.loads((tmp_path/(label+'.qc.json')).read_text()))
    baseline, original=fit('original',[])
    fallback, actual=fit('certified',['--ibd-psd-budget-mib','8'])
    assert actual.pop('ibd_psd_check')['method']=='principal_cholesky'
    assert fallback==baseline and actual==original
    # Exercise the actual spectral fallback, including deletion refits, when
    # certification is unavailable on this fit's measured matrix.
    monkeypatch.setattr('snipar.rdr_power.principal_kinship._lower_bound',lambda k: None)
    fallback, actual=fit('fallback',['--ibd-psd-budget-mib','8'])
    assert actual.pop('ibd_psd_check')=={'method':'spectral_fallback'}
    assert fallback==baseline and actual==original
