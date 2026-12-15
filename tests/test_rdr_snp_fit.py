"""Independent dense trace checks for simultaneous segregation kernels."""
import csv
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from snipar import rdr_snp_fit as fit


def cohort():
    rng = np.random.default_rng(405)
    n = 42
    families = np.repeat([f"F{i:02d}" for i in range(n//2)], 2)
    kernels, instruments = [], []
    for _ in range(3):
        founder_mean = np.repeat(rng.normal(size=(n//2, 60)), 2, axis=0)
        z = rng.normal(size=(n, 60))
        g = (founder_mean + z) / np.sqrt(2)
        kernels.append(g @ g.T / g.shape[1])
        instruments.append(z @ z.T / z.shape[1])
    perm = rng.permutation(n)
    return (rng.normal(size=n), rng.normal(size=(n,1)), families, perm,
            kernels, instruments, [("F00", "F09"), ("F01", "F03")])


def test_two_bins_plus_anchor_match_dense_equations(tmp_path, monkeypatch):
    y, x, f, perm, k, q, excluded = cohort()
    n = len(y)
    kin = k[-1]
    anchor = q[-1].copy()
    bins = [(str(i), k[i][np.ix_(perm, perm)], q[i][np.ix_(perm, perm)]) for i in range(2)]
    inv = np.argsort(perm)
    h, qc = fit.estimate(y, x, f, bins, inv, excluded, tmp_path, ("0",), (kin, anchor),
                         fitted_se=(["1"], 256, 17))
    fam = (f[:, None] == f[None, :]).astype(float)
    w = .8*np.eye(n) + .2*fam
    spec, basis = np.linalg.eigh(w)
    root = (basis * spec**.5) @ basis.T
    inverse = np.linalg.inv(w)
    d = np.column_stack((np.ones(n), x))
    p = np.eye(n) - d @ np.linalg.pinv(d)
    raw_scores = [anchor]
    for kk, qq in zip(k[:2], q[:2]):
        mask = fam == 0
        for left, right in excluded:
            mask &= ~((f[:,None]==left) & (f[None,:]==right))
            mask &= ~((f[:,None]==right) & (f[None,:]==left))
        raw_scores.append(inverse @ (qq * mask) @ inverse)
        pairs = np.array([(i,j) for i in range(n) for j in range(i+1,n) if f[i] == f[j]])
        contrasts = np.eye(n)[pairs[:,0]] - np.eye(n)[pairs[:,1]]
        dist = .5*np.diag(contrasts @ kk @ contrasts.T)
        raw_scores.append(contrasts.T @ np.diag(.5*(dist-dist.mean())) @ contrasts)
    raw_scores.extend((inverse, np.linalg.solve(root, fam) @ np.linalg.inv(root)))
    scores = [p @ a @ p for a in raw_scores]
    vp = y @ p @ y / n
    kd = [a/(np.trace(a)/n - a.mean()) for a in (kin, k[0], k[1])]
    design = np.array([[np.trace(a @ b) for b in [*kd, np.eye(n), fam]] for a in scores])
    gram = np.array([[np.trace(a @ w @ b @ w) for b in scores] for a in scores])
    numer = np.array([y @ a @ y for a in scores])
    exact = np.linalg.solve(design.T @ np.linalg.solve(gram, design),
                            design.T @ np.linalg.solve(gram, numer))
    np.testing.assert_allclose(qc["response"], design, atol=5e-12)
    np.testing.assert_allclose(qc["working_gram"], gram, atol=5e-11)
    np.testing.assert_allclose(qc["numerators"], numer, atol=2e-12)
    np.testing.assert_allclose([h["residual_ibd"], h["common_snp"], h["snp:1"]], exact[:3]/vp)
    assert h["total"] == pytest.approx(exact[:3].sum()/vp)
    _, covariance, _ = fit.working_statistics(h, qc, ["0"])
    solver = np.linalg.solve(design.T @ np.linalg.solve(gram, design),
                             np.linalg.solve(gram, design).T)
    total_operator = np.einsum("i,ijk->jk", solver[:3].sum(axis=0), scores) - h["total"]*p/n
    total_index = list(h).index("total")
    np.testing.assert_allclose(covariance[total_index, total_index],
                               2*np.trace(total_operator @ w @ total_operator @ w))
    from scipy.optimize import nnls
    from snipar import rdr_snp_uncertainty
    report = qc["fitted_component_se"]
    # Independent whitening by Cholesky and trace using explicit projected scores.
    chol = np.linalg.cholesky(gram)
    theta = nnls(np.linalg.solve(chol, design), np.linalg.solve(chol, numer/vp))[0]
    np.testing.assert_allclose(list(report["coefficients"].values()), theta, atol=1e-10)
    fitted = sum(t*K for t, K in zip(theta, [*kd, np.eye(n), fam]))
    B = [np.einsum("i,ijk->jk", solver[j], scores) - exact[j]*p/(vp*n) for j in (2,1)]
    expected = np.array([[2*np.trace(a@fitted@b@fitted) for b in B] for a in B])
    np.testing.assert_allclose(report["covariance"], expected, atol=1e-10)
    assert report["trace"] == "exact"
    monkeypatch.setattr(rdr_snp_uncertainty, "EXACT_LIMIT", 0)
    _, sim = fit.estimate(y, x, f, bins, inv, excluded, tmp_path, ("0",), (kin, anchor),
                          fitted_se=(["1"], 4096, 17))
    sampled = sim["fitted_component_se"]
    np.testing.assert_allclose(sampled["covariance"], expected, atol=.04*expected.diagonal().max())
    for k, row in enumerate(sampled["rows"]):
        assert abs(row["fitted_se"] - np.sqrt(expected[k,k])) < 5*row["trace_mcse"]
    assert qc["score_rank"] == 7


def test_rank_failure_does_not_drop_a_bin(tmp_path):
    y, x, family, _, ks, qs, excluded = cohort()
    bins = [(name, ks[0], qs[0]) for name in ["copy1", "copy2"]]
    with pytest.raises(ArithmeticError, match="Unidentified.*copy1.*copy2"):
        fit.estimate(y, x, family, bins, np.arange(len(y)), excluded, tmp_path)


def test_singleton_design_uses_identifiable_nuisance(tmp_path):
    y, x, _, _, ks, qs, excluded = cohort()
    family = np.array([str(i) for i in range(len(y))])
    h, qc = fit.estimate(y, x, family, [("array", ks[0], qs[0])], np.arange(len(y)), excluded,
                         tmp_path)
    assert qc["score_rank"] == 2
    assert qc["kernel_names"] == ["snp:array", "individual_residual"]
    assert "common_snp" not in h and "total" not in h
    assert h["snp_sum"] == h["snp:array"]


def write(path, fields, rows):
    with path.open("w",newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(fields.split())
        w.writerows(rows)


@pytest.mark.parametrize("option", ["working_se", "fitted_component_se"])
def test_explicit_se_conflicts_with_pedigree_deletions(option):
    opt = SimpleNamespace(jackknife_groups=4, **{option: True})
    with pytest.raises(ValueError, match="single fit"):
        fit.fitted_se_enabled(opt)


def test_snp_only_cli_and_ratio_jackknife(tmp_path):
    y, x, family, perm, ks, qs, _ = cohort()
    n = len(y)
    ids = np.array([f"0{i}" for i in range(n)])
    block = np.repeat([f"B{i}" for i in range(7)], 6)
    ped = [[f, i, f+"M", f+"P", b] for f,i,b in zip(family, ids, block)]
    pheno = [[i, a, b] for i,a,b in zip(ids[::-1], y[::-1], x[::-1,0])]
    missing = 10
    pheno[n-1-missing][1] = "NA"
    write(tmp_path/"ped", "family_id child_id mother_id father_id block_id", ped)
    write(tmp_path/"pair", "family1 family2", [])
    write(tmp_path/"ph", "id y age", pheno)
    manifest = dict(format="snipar-snp-grm-v1", bins=[], pedigree="ped", excluded_families="pair")
    for name, value in [("ids",ids),("families",family),("blocks",block)]:
        manifest[name] = name+".npy"
        np.save(tmp_path/manifest[name], value[perm])
    for j in range(2):
        pair = dict(name=f"b{j}", markers=60, K=f"k{j}.npy", Q=f"q{j}.npy")
        manifest["bins"].append(pair)
        for name, mat in [("K",ks[j]),("Q",qs[j])]:
            np.save(tmp_path/pair[name], mat[np.ix_(perm,perm)])
    (tmp_path/"manifest.json").write_text(json.dumps(manifest))
    opt = SimpleNamespace(matrices=tmp_path, pedigree=None, phenotypes=tmp_path/"ph", trait="y",
                          covariates=["age"], between_only=False, design=None, grm=None,
                          common_bins=["b1"], jackknife_groups=4, work_dir=None, out=tmp_path/"out")
    estimates, qc = fit.run(opt)
    assert qc["complete_n"] == n-1
    assert {r["parameter"] for r in estimates} == {"snp:b0", "snp:b1", "snp_sum", "common_snp"}
    with (tmp_path/"out.jackknife.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    b = np.array([float(r["common_snp"]) for r in rows[1:]])
    snp = [r for r in estimates if r["parameter"] == "common_snp"][0]
    assert snp["se"]**2 == pytest.approx(3/4*((b-b.mean())**2).sum())
    take = np.arange(n) != missing
    groups = fit.jackknife_groups(block[take], 4)
    for g, row in enumerate(rows[1:]):
        ok = np.flatnonzero(take)[groups != g]
        d = np.column_stack((np.ones(len(ok)), x[ok]))
        residual = y[ok] - d @ np.linalg.lstsq(d, y[ok], rcond=None)[0]
        assert float(row["vp"]) == pytest.approx(np.mean(residual**2))
    opt.fitted_component_se = True
    opt.rare_bins = ["b0"]
    opt.component_se_probes = 128
    opt.component_se_seed = 731
    with pytest.raises(ValueError, match="single fit"):
        fit.run(opt)
    opt.jackknife_groups = None
    _, single = fit.run(opt)
    assert single["jackknife_groups"] == 0 and len(single["fits"]) == 1
    with (tmp_path/"out.fitted_components.tsv").open() as handle:
        allocations = list(csv.DictReader(handle, delimiter="\t"))
    assert [r["parameter"] for r in allocations] == ["rare_snp", "common_snp"]
    assert all(float(r["fitted_se"]) > 0 for r in allocations)
    assert float(allocations[1]["h2"]) == pytest.approx(float(snp["h2"]))
    opt.rare_bins = ["b1"]
    with pytest.raises(ValueError, match="disjoint"):
        fit.run(opt)
    opt.fitted_component_se = False
    opt.rare_bins = []
    opt.jackknife_groups = 9
    with pytest.raises(ValueError, match="number of measured pedigree blocks"):
        fit.run(opt)
    opt.jackknife_groups = 4
    opt.common_bins = ["unknown"]
    with pytest.raises(ValueError, match="distinct names"):
        fit.run(opt)


def test_budgeted_single_bin_family_blocks(tmp_path, monkeypatch):
    from snipar import resources
    monkeypatch.setattr(resources, 'get_memory_budget', lambda: 1024**3)
    rng = np.random.default_rng(149)
    families = np.repeat(np.array([f'f{i:02d}' for i in range(24)]), rng.integers(1, 5, 24))
    n = len(families)
    x = rng.normal(size=(n, 3))
    y = x.sum(1) + rng.normal(size=n)
    chip, deviations = [rng.normal(size=(n, 60)) for _ in range(2)]
    perm = rng.permutation(n)
    bins = [('chip', chip[perm] @ chip[perm].T / 60, deviations[perm] @ deviations[perm].T / 60)]
    excluded = [('f01', 'f08'), ('f08', 'f01'), ('f03', 'outside')]
    for drop in ([], ['f01', 'f09', 'f15']):
        keep = np.flatnonzero(~np.isin(families, drop))
        order = np.argsort(perm)[keep]
        args = (y[keep], x[keep], families[keep], bins, order, excluded, tmp_path, ['chip'])
        full, dense = fit.estimate(*args)
        fast, block = fit.estimate(*args, family_block_budget_bytes=1024**3)
        assert block['equation_evaluation'] == 'family_blocks'
        for key in full:
            np.testing.assert_allclose(fast[key], full[key], rtol=1e-10, atol=1e-10)
        for key in ('working_gram', 'response', 'numerators', 'vp', 'score_rank', 'score_min_eigenvalue',
                    'design_condition', 'response_identity_error', 'sibling_pairs', 'excluded_distinct_family_pairs'):
            np.testing.assert_allclose(block[key], dense[key], rtol=1e-10, atol=1e-10)
        for key in ('score_names', 'kernel_names', 'zero_score_directions'):
            assert block[key] == dense[key]
        fallback, qc = fit.estimate(*args, family_block_budget_bytes=1)
        assert 'equation_evaluation' not in qc
        assert fallback == full
