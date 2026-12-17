"""Numerical and end-to-end checks for the origin-specific common additive slope."""
import csv
import json
import sqlite3

import numpy as np
import pytest

from snipar.rdr_power.bank import ORIGINS, origin_bank
from snipar.rdr_power.cli import main
from snipar.rdr_power.quadratic import covariance_weights, gram_terms, weighting
from snipar.rdr_reml_grm import build
from snipar.scripts.rdr import main as rdr
from test_rdr import check


@pytest.mark.parametrize("denominator", ["qr", "q2"])
def test_raw_origin_moments_collapse_and_overlap(denominator):
    rng = np.random.default_rng(81)
    ids = np.array([str(i) for i in range(9)])
    left, right = np.triu_indices(len(ids), 1)
    columns = rng.normal(size=(len(left), 5))
    columns[0] = [1, 0, 0, -1, 0]  # Cancellation-only row.
    columns[:, 4] = 0
    pooled = columns.sum(1)
    edge = dict(ids=ids, i=left, j=right, q_origin=columns, q=pooled,
                r=rng.normal(size=len(left)), chan=np.full(len(left), 5))
    retained = ids[:-1]
    names, kernels, response, stages = origin_bank(edge, retained, duo_trio_denominator=denominator)
    rows = right < len(retained)
    z = rng.normal(size=len(retained))
    norm = np.linalg.norm(columns[rows, :4], axis=0)
    yprod = z[left[rows]] * z[right[rows]]
    component = np.array([k.values(z) for k in kernels])
    target = pooled[rows] if denominator == "q2" else edge["r"][rows]
    np.testing.assert_allclose(component * norm, columns[rows, :4].T @ yprod)
    np.testing.assert_allclose(component @ norm, pooled[rows] @ yprod)
    np.testing.assert_allclose(response * norm, columns[rows, :4].T @ target)
    np.testing.assert_allclose(response @ norm, pooled[rows] @ target)
    assert names == ["duo_trio:" + kind for kind in ORIGINS[:4]]
    assert stages["duo_trio"]["edge_rows"] == rows.sum()
    if denominator == "q2":
        assert not np.isclose(response @ norm, (columns[rows] ** 2).sum())
    # Compare the joint weights against dense Gaussian outcome propagation
    # including shared individuals, sibling covariance and VP uncertainty.
    n = len(retained)
    fam = np.repeat(np.arange(n//2),2)
    w_family = .6*np.eye(n) + .4*(fam[:, None] == fam)
    p = np.eye(n) - np.ones((n,n))/n
    dense = [p @ k.matrix.toarray() @ p - .37*d*p/n for k,d in zip(kernels,response)]
    cov = np.array([[np.trace(a @ w_family @ b @ w_family) for b in dense] for a in dense])
    gold = np.linalg.solve(cov, response)
    gold /= gold @ response
    actual = weighting(gram_terms(kernels, fam), .4, .37, np.arange(4), response=response)
    np.testing.assert_allclose(actual, gold, atol=1e-13)
    np.testing.assert_allclose(actual@response, 1.)
    pooled_weights = norm / (norm@response)
    assert actual@cov@actual <= pooled_weights@cov@pooled_weights + 1e-10


def test_weak_empty_and_redundant_controls():
    # Nonzero zero-response control improves upon a standalone first stage.
    cov = np.array([[4.,1.,1.],[1.,1.,1.],[1.,1.,1.]])
    response = np.array([2.,0.,0.])
    w = covariance_weights(cov,response)
    np.testing.assert_allclose([w[0], w[1]+w[2], w@response], [.5,-.5,1.])
    np.testing.assert_allclose(w@cov@w, .75)
    ext = np.zeros((4,4))
    ext[:3,:3] = cov
    np.testing.assert_allclose(covariance_weights(ext,np.r_[response,0]), np.r_[w,0])
    with pytest.raises(ValueError,match="information"):
        covariance_weights(cov,np.zeros(3))


@pytest.mark.parametrize("denominator", ["qr", "q2"])
def test_origin_cli_and_all_unresolved_equivalence(tmp_path, denominator):
    check(tmp_path)
    hbd = tmp_path / "hbd"
    hbd.write_text("id\tchrom\tstart_cm\tend_cm\n")
    grm = tmp_path / "grm.npz"
    build(tmp_path/"gen",tmp_path/"seg",tmp_path/"mask",hbd,grm)
    database = tmp_path / "origin.sqlite"
    rdr(["design","--pedigree",str(tmp_path/"ped"),"--genotyped",str(tmp_path/"gen"),
         "--segments",str(tmp_path/"seg"),"--origins",str(tmp_path/"orig"),"--mask",str(tmp_path/"mask"),
         "--origin-policy","fallback","--origin-resolved","--out",str(database)])
    args = ["--grm",str(grm),"--phenotypes",str(tmp_path/"ph"),"--covariates","age",
            "--duo-trio-denominator",denominator,"--jackknife-groups","3"]
    def run(path, extra, prefix):
        main(["--design",str(path),"--out",str(tmp_path/prefix),*args,*extra], joint12=True)
        with (tmp_path/(prefix+".estimates.tsv")).open() as f:
            fits = {row["method"]: row for row in csv.DictReader(f,delimiter="\t")}
        return fits,json.loads((tmp_path/(prefix+".qc.json")).read_text())
    old, old_qc = run(database,["--one-step"],"base")
    new, qc = run(database,["--origin-resolved"],"split")
    for field in ["h2","working_se","jackknife_se"]:
        np.testing.assert_allclose(float(old["joint12"][field]),float(new["joint12"][field]),atol=1e-9)
    notes = qc["working_component_diagnostics"]["origin_resolved"]
    np.testing.assert_allclose(sum(notes["weights_times_response"].values()),1.,atol=1e-9)
    assert "contrast_reml" in qc["weights"]["joint12_origin"]
    assert "within" in qc["weights"]["joint12_origin"]
    assert not set(qc["weights"]["joint12_origin"]).intersection(["sib_duo","duo_trio","trio_trio"])
    assert len(qc["jackknife_h2"]["joint12_origin"]) == 3
    assert any(":" in key for key in qc["weights"]["joint12_origin"])
    with sqlite3.connect(database) as db:
        db.execute("UPDATE origin_cross_pairs SET q_pp=0,q_pm=0,q_mp=0,q_mm=0,q_u=q")
    unknown, reduced = run(database,["--origin-resolved"],"unknown")
    for field in ["h2","working_se","jackknife_se"]:
        np.testing.assert_allclose(float(unknown["joint12_origin"][field]),float(unknown["joint12"][field]),atol=1e-8)
    np.testing.assert_allclose(reduced["jackknife_h2"]["joint12_origin"],old_qc["jackknife_h2"]["joint12"],atol=1e-8)


def test_eigenbasis_diagonal_sparse_dense_lowrank_and_pooled_identity():
    from scipy import sparse
    from snipar.rdr_power.contrast import mode_quadratics, sibling_basis
    from snipar.rdr_power.quadratic import Quadratic
    rng = np.random.default_rng(8092)
    n = 100
    basis = sibling_basis(np.repeat(np.arange(n//2),2))
    vectors = rng.normal(size=(basis.shape[0],15))
    score1 = sparse.random(n,n,density=.03,random_state=rng,format="csr")
    score1 = (score1+score1.T).tocsr()
    dense = rng.normal(size=(n,n))
    dense[81:,:] = 0
    dense[:,81:] = 0
    score2 = sparse.csr_matrix(dense+dense.T)
    u = rng.normal(size=(n,2))
    h = np.array([[0.,.4],[.4,-.1]])
    pieces = [Quadratic(2*score1 - 3*score2, u, -3*h),Quadratic(score1),Quadratic(score2,u,h)]
    directions = basis.T @ vectors
    expected = np.stack([k.values(directions) for k in pieces])
    np.testing.assert_allclose(mode_quadratics(basis,vectors,pieces,{0:[(1,2),(2,-3)]},block_size=4),
                               expected,atol=1e-10)


def test_pooled_pseudoinverse_cutoff_and_origin_scale_invariance():
    # The unflagged fitter retains its published rank cutoff and normalization.
    scale = np.array([1.,3.,.65])
    for epsilon in [0.,1e-10,1.9e-9,2.1e-9,1e-6]:
        corr = np.eye(3)
        corr[0,1] = corr[1,0] = 1-epsilon
        cov = corr*np.outer(scale,scale)
        sd = np.sqrt(np.diag(cov))
        old = np.linalg.pinv(cov/np.outer(sd,sd),hermitian=True,rcond=1e-9) @ (1/sd) / sd
        np.testing.assert_array_equal(covariance_weights(cov),old/old.sum())
    # Splitting or changing the units of a redundant control leaves its
    # contribution to the optimally weighted quadratic unchanged.
    cov = np.array([[4.,1.,1.],[1.,1.,1.],[1.,1.,1.]])
    derivative = np.array([2.,0.,0.])
    before = covariance_weights(cov,derivative)
    units = np.array([.01,80.,.0001])
    after = covariance_weights(cov*np.outer(units,units),derivative*units)
    np.testing.assert_allclose(before,after*units,atol=1e-10)


def test_origin_only_singleton_first_stage_can_survive_pooled_cancellation():
    from snipar.rdr_power.cli import estimate
    ids = np.array([str(i) for i in range(14)])
    left, right = np.triu_indices(len(ids), 1)
    rng = np.random.default_rng(94163)
    direction = rng.normal(size=len(left))
    origins = np.zeros((len(left),5))
    origins[:,0], origins[:,3] = direction, -direction
    edge = dict(ids=ids, i=left, j=right, chan=np.full(len(left),4), q=origins.sum(1),
                q_origin=origins, r=direction, sib=np.empty((0,4)), singleton_parent_design=True)
    y = rng.normal(size=len(ids))
    args = (None,edge,ids,None,ids,y,np.empty((len(ids),0)),[.4,.1,.5],[.4,0,0,.6])
    fits,qc = estimate(*args,joint12=True,origin_resolved=True)
    assert "joint12" not in fits
    primary, _ = estimate(*args, joint12=True, origin_resolved=True, primary_origin=True)
    assert primary["joint12"]["h2"] == fits["joint12_origin"]["h2"]
    assert "joint12_pooled" not in primary
    np.testing.assert_allclose(sum(fits["joint12_origin"]["response_weights"].values()),1.)
    assert qc["working_component_diagnostics"]["origin_resolved"]["working_covariance"]["covariance_rank"] == 1


@pytest.mark.parametrize("channel,label,symmetric", [
    (1, "sib_sib", True), (2, "sib_duo", False), (3, "sib_trio", False),
    (4, "duo_duo", True), (5, "duo_trio", False), (6, "trio_trio", True),
])
def test_origin_grouping_precedes_scaling_and_projection(channel, label, symmetric):
    """Check the actual pair products, including overlapping PM and MP and U."""
    from snipar.rdr_power.bank import pooled_origin_combinations
    ids = np.array(list("abcd"))
    i, j = np.triu_indices(len(ids), 1)
    a = np.array([[1., 3, -2, 1, .5], [0, -2, 2, 0, 0], [1, 1, 1, -1, -2],
                  [1, 0, 3, -1, 0], [0, 4, 1, 3, 2], [1, 1, 4, 0, 1]])
    # The input owner keeps immutable, ordered columns across refits.
    a.setflags(write=False)
    q = a.sum(1)
    r = np.arange(1., 7)
    edge = dict(ids=ids, i=i, j=j, q_origin=a, q=q, r=r, chan=np.full(len(i), channel))
    z = np.array([2., -1., .3, -.4])
    raw = np.stack([a[:, 0], a[:, 1]+a[:, 2], a[:, 3], a[:, 4]], axis=1) if symmetric else a
    order = ["PP", "mixed", "MM", "U"] if symmetric else list(ORIGINS)
    norms = np.linalg.norm(raw, axis=0)
    names, ops, d, stages = origin_bank(edge, ids)
    assert names == [label + ":" + k for k in order]
    assert stages[label]["origin_order"] == order
    np.testing.assert_allclose(stages[label]["sum_qo_qp"], raw.T @ raw)
    vals = np.array([op.values(z) for op in ops])
    np.testing.assert_allclose(vals * norms, raw.T @ (z[i]*z[j]), atol=1e-13)
    np.testing.assert_allclose(d * norms, raw.T @ r, atol=1e-13)
    combo = pooled_origin_combinations([label] + names, stages)[0]
    recovered = sum(weight*vals[pos-1] for pos, weight in combo)
    np.testing.assert_allclose(recovered, q @ (z[i]*z[j]) / (q @ r))
    # Changing arbitrary same-type family order may exchange PM and MP on
    # any subset of pairs. The resulting fitted kernels must be identical.
    if symmetric:
        flipped = a.copy()
        flipped[i % 2 == 0, 1:3] = a[i % 2 == 0, 2:0:-1]
        other = dict(edge, q_origin=flipped, i=np.where(i % 2, i, j), j=np.where(i % 2, j, i))
        _, rev, resp, _ = origin_bank(other, ids)
        np.testing.assert_array_equal(resp, d)
        for left, right in zip(ops, rev):
            np.testing.assert_array_equal(left.matrix.toarray(), right.matrix.toarray())


def test_mixed_origin_cancellation_and_unresolved_fallback():
    ids = np.array(list("abc"))
    i, j = np.triu_indices(3, 1)
    a = np.array([[0., 1, -1, 0, 2], [1., 3, -3, 0, -1], [0., 0, 0, 0, 2]])
    edge = dict(ids=ids, i=i, j=j, q_origin=a, q=a.sum(1), r=np.ones(3), chan=np.full(3, 4))
    names, _, _, qc = origin_bank(edge, ids)
    assert names == ["duo_duo:PP", "duo_duo:U"]
    assert qc["duo_duo"]["sum_qo_squared"][1] == 0
    edge["chan"][:] = 6
    assert not origin_bank(edge, ids, include_trio_trio=False)[0]
