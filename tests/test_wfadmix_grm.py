"""Validate sparse GLS against a dense fit with explicit sibling intercepts."""
import csv
import json

import numpy as np
import pytest

from snipar.wfadmix.estimate import fit_file
from snipar.wfadmix.grm import fit_grm, main

pytest.importorskip("snipar.slmm")


def _example(root, families=30):
    rng = np.random.default_rng(118)
    scores, edges = root / "data.tsv", root / "rels.seg"
    data, design, groups, ids = [], [], [], []
    for i in range(families):
        u = rng.dirichlet([1., 1., 1.], size=(4, 2))
        if i == 0:
            u[:] = [0, 1, 0]  # a complete but uninformative family
        p, q = u[:2].mean(axis=0)
        kind = i % 3
        for j in range(2 + int(kind == 2)):
            x = u[j+1, 0]
            h = u[j+1, 1] / 2
            y, v = rng.normal(size=2)
            child = f"{i}.{j}"
            ids.append(child)
            groups.append(i)
            empty = [""]*3
            data.append([f"f{i}", child, f"M{i}" if kind < 2 else "", f"F{i}" if kind == 0 else "",
                         y, v, *x, *(p if kind < 2 else empty), *(q if kind == 0 else empty),
                         *(h if kind < 2 else empty)])
            direct = (x-(p+q)/2, h-p/2, x)[kind]
            # Explicit family dummies make the dense reference independent
            # of the sparse Helmert implementation.
            design.append(np.r_[direct[:2], (kind == 0)*np.r_[1, v, p[:2], q[:2]],
                                (kind == 1)*np.r_[1, v, p[:2]], (kind == 2)*v,
                                (kind == 2)*np.eye(families//3)[i//3]])
    with scores.open("w") as dest:
        w = csv.writer(dest, delimiter="\t", lineterminator="\n")
        w.writerow(["family","child","parent1","parent2","y","v"]
                   + [p+"_"+k for p in ("x","p1","p2","t1") for k in ("A","B","C")])
        w.writerows(data)
    n = len(groups)
    family = np.array(groups)
    s = (family[:,None] == family[None,:]).astype(float)
    k = .4*s + .6*np.eye(n)
    for i in range(0, families, 2):
        a, b = ids.index(f"{i}.0"), ids.index(f"{i+1}.0")
        k[a,b] = k[b,a] = .2
    with edges.open("w") as dest:
        print("ID1 ID2 relatedness", file=dest)
        for i,j in zip(*np.tril(k, -1).nonzero()):
            print(ids[j], ids[i], k[i,j], file=dest)
        print("0.1 1.1 0.05", file=dest)  # excluded at the default cutoff
        print("0.1 other 0.2", file=dest)
    return dict(path=scores, axes=["A", "B"], baseline="C", covariates=["v"], grm=edges), (
        np.array(design), np.array([row[4] for row in data]), family//2, k, s)


def test_sparse_fit_matches_explicit_dense_family_dummies(tmp_path):
    args, (z, y, cluster, k, s) = _example(tmp_path)
    out = fit_grm(**args, variance_components=(.6, .35, .5))
    fit = out["models"]["pooled"]
    v = .6*k + .35*s + .5*np.eye(len(y))
    w = np.linalg.solve(v, z)
    cov = np.linalg.inv(z.T @ w)
    beta = cov @ (w.T @ y)
    np.testing.assert_allclose(fit["beta"], beta[:2], atol=1e-11)
    np.testing.assert_allclose(fit["covariance"], cov[:2,:2], atol=1e-11)
    score = w * (y - z @ beta)[:,None]
    sums = np.array([score[cluster == j].sum(axis=0) for j in np.unique(cluster)])
    influence = sums @ cov[:, :2]
    sandwich = influence.T @ influence * len(sums)/(len(sums)-1)
    np.testing.assert_allclose(fit["component_sandwich"]["covariance"], sandwich, atol=1e-11)
    assert fit["families"] == 30 and fit["zero_contrast_families"] == 1
    assert out["graph"]["between_family_pairs"] == out["graph"]["connected_components"] == 15


def test_identity_covariance_matches_primary_estimating_equations(tmp_path):
    args, _ = _example(tmp_path)
    fit = fit_grm(**args, variance_components=[0,0,1])["models"]["pooled"]
    args.pop("grm")
    ordinary = fit_file(**args)["models"]["pooled"]
    np.testing.assert_allclose(fit["beta"], ordinary["beta"], atol=1e-12)


def test_reml_cli_and_likelihood(tmp_path):
    args, (z, y, _, k, s) = _example(tmp_path)
    path = tmp_path / "run.json"
    main(["--scores", str(args["path"]), "--axes", "A", "B", "--baseline", "C",
          "--covariates", "v", "--grm", str(args["grm"]), "--out", str(path)])
    values = json.loads(path.read_text())
    assert values["variance_method"] == "REML"
    vc = values["variance_components"]
    v = vc["grm"]*k + vc["family"]*s + vc["residual"]*np.eye(len(y))
    # REML stationarity checked in the dense, untransformed family model.
    w = np.linalg.solve(v,z)
    p = np.linalg.inv(v) - w @ np.linalg.solve(z.T @ w, w.T)
    py = p @ y
    for label, kernel in zip(("grm","family","residual"), (k,s,np.eye(len(y)))):
        gradient = np.trace(p @ kernel) - py @ kernel @ py
        assert gradient >= -.01
        if vc[label] > .0001:
            assert gradient < .01


def test_reject_duplicate_pair_and_missing_grm(tmp_path):
    args, _ = _example(tmp_path)
    args["grm"].write_text("ID1 ID2 PropIBD\n0.0 0.1 .4\n0.1 0.0 .4\n")
    with pytest.raises(ValueError, match="Duplicate"):
        fit_grm(**args)
    args["grm"].write_text("ID1 ID2 PropIBD\nother pair .4\n")
    with pytest.raises(ValueError, match="No retained"):
        fit_grm(**args)


def test_only_siblings_drop_redundant_family_kernel(tmp_path):
    args, _ = _example(tmp_path)
    lines = args["path"].read_text().splitlines()
    sibs = [r for r in lines[1:] if int(r.split("\t")[0][1:]) % 3 == 2]
    args["path"].write_text("\n".join([lines[0]] + sibs) + "\n")
    result = fit_grm(**args)
    assert set(result["redundant_components"]) == {"family", "grm"}
    assert result["models"]["pooled"]["transformed_rows"] == 20
