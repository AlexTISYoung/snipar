"""Check signed tagging, correlated errors and the normal file-based meta entry point."""
import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from snipar.family_meta import (
    cohort_first_estimates,
    meta_terms,
    meta_weights,
    projection_gram,
    run_meta,
)
from snipar.scripts.family_ld import main


def test_signed_pool_matches_direct_projection_with_overlap_and_missing():
    rng = np.random.default_rng(19)
    m, c, p = 6, 3, 12
    a, b = rng.normal(size=(2, m, c, p))
    beta = rng.normal(size=(m, c, 2))
    se = rng.uniform(0.1, 0.5, size=beta.shape)
    se[2, 1, 0] = np.nan
    r = np.eye(c)
    r[0, 1] = r[1, 0] = 0.4
    gram = projection_gram(a, b)
    pred = meta_terms(gram, beta, se, 7, [r, None])
    for k in range(m):
        weights, variances, effects = [], [], []
        for t in range(2):
            use = np.isfinite(se[k, :, t])
            s = se[k, use, t]
            cov = s[:, None] * s[None, :] * (r if t == 0 else np.eye(c))[np.ix_(use, use)]
            iv = np.linalg.solve(cov, np.ones(sum(use)))
            w = np.zeros(c)
            w[use] = iv / iv.sum()
            weights.append(w)
            variances.append(1 / iv.sum())
            effects.append(w @ beta[k, :, t])
        w1, w2 = weights
        transfer = ((w1 @ a[k]) @ (w2 @ b[k]) + (w1 @ b[k]) @ (w2 @ a[k])) / (2 * p)
        sd = np.sqrt(np.prod(variances))
        np.testing.assert_allclose(pred[k, 2], [transfer / (7 * sd), np.prod(effects) / sd])
    # Both cohorts can have high LD while their signed profiles cancel.
    A = np.array([[[1.0, -2.0], [-1.0, 2.0]]])
    x = meta_terms(projection_gram(A, A), np.ones((1, 2, 1)), np.ones((1, 2, 1)), 2)
    np.testing.assert_allclose(x[0, 0, 0], 0.0, atol=1e-14)
    with pytest.raises(ValueError):
        meta_weights(beta[:, :, 0], se[:, :, 0], np.ones((c, c)))


def test_meta_files(tmp_path):
    rng = np.random.default_rng(378)
    m, p = 21, 32
    cohorts = []
    for c in range(2):
        rows = []
        caches = {}
        for chromosome in range(1, 4):
            chrom = str(chromosome)
            snp = [f"v{chrom}_{j}" for j in range(m)]
            A, B = rng.normal(size=(2, m, p)) + np.arange(m)[:, None] / 5
            path = tmp_path / f"{c}.{chrom}.npz"
            np.savez(
                path,
                chrom=np.repeat(chrom, m),
                pos=np.arange(1, m + 1),
                snp=snp,
                a1=np.repeat("A", m),
                a2=np.repeat("C", m),
                scale=np.ones(m),
                segvar=np.repeat(0.4, m),
                ld=(A * B).mean(axis=1),
                project_a=A,
                project_b=B,
                seed=4,
                probes=p,
                reference_digest="fixture:shared alleles and scales",
                n_causal=m,
                reference_mode="split",
            )
            caches[chrom] = path.name
            for j in range(m):
                rows.append(
                    [
                        chrom,
                        snp[j],
                        j + 1,
                        "C" if c else "A",
                        "A" if c else "C",
                        (-1 if c else 1) * (0.1 + j * 0.02),
                        0.05,
                    ]
                )
        path = tmp_path / f"{c}.sumstats.gz"
        pd.DataFrame(
            rows, columns=["chromosome", "SNP", "pos", "A1", "A2", "direct_Beta", "direct_SE"]
        ).to_csv(path, index=False, sep="\t")
        cohorts.append(dict(name=f"c{c}", sumstats=[[path.name], [path.name]], caches=caches))
    config = dict(cohorts=cohorts, target_weights=[0.5, 0.5], phenotype_variances=[1.0, 1.0])
    manifest = tmp_path / "meta.json"
    manifest.write_text(json.dumps(config))
    out = tmp_path / "result.json"
    run_meta(SimpleNamespace(manifest=str(manifest), out=str(out)))
    r = json.loads(out.read_text())
    assert r["n_causal"] == 63 and r["n_test_by_moment"] == [63, 63, 63]
    assert r["estimate"]["rg"] == pytest.approx(1.0)
    assert r["estimate"]["h2_1"] == pytest.approx(r["estimate"]["v1"] * 0.4)
    assert r["chromosome_jackknife_se"]["v1"] is not None

    pooled = r["cohort_first"]
    assert pooled["estimate"]["rg"] == pytest.approx(1.0)
    assert pooled["chromosome_jackknife_se"]["seg1"] is not None
    # Scalar caches contain all the data a cohort-first estimate needs.
    for cohort in cohorts:
        for name in cohort["caches"].values():
            path = tmp_path / name
            with np.load(path) as cache:
                scalar = {k: cache[k] for k in cache.files if not k.startswith("project_")}
            np.savez_compressed(path, **scalar)
    main(["meta", "--combine", "cohort", "--manifest", str(manifest), "--out", str(out)])
    scalar = json.loads(out.read_text())["cohort_first"]
    for key, num in pooled["estimate"].items():
        assert scalar["estimate"][key] == pytest.approx(num)
        assert scalar["chromosome_jackknife_se"][key] == pytest.approx(
            pooled["chromosome_jackknife_se"][key]
        )
    with pytest.raises(ValueError, match="missing cache fields"):
        main(["meta", "--combine", "signed", "--manifest", str(manifest), "--out", str(out)])


def test_cohort_first_heterogeneous_effects_and_variances():
    x = np.linspace(0.2, 5, 65)
    weights = np.array([0.25, 0.75])
    factors = np.array([0.25, 0.6])
    slopes = np.array([[0.3, 0.2, -0.2], [0.1, 0.8, 0.15]])
    terms = np.empty((len(x), 2, 3, 2))
    for c in range(2):
        for t in range(3):
            terms[:, c, t, 0] = x
            terms[:, c, t, 1] = [1.0, 1.2, 0.35][t] + slopes[c, t] * x
    mixture, fitted = cohort_first_estimates(terms, factors, weights, [2.0, 1.0])
    a, b, cov = (weights * factors) @ slopes
    np.testing.assert_allclose(
        [mixture[k] for k in ("seg1", "seg2", "seg12", "h2_1", "h2_2", "rg")],
        [a, b, cov, a / 2, b, cov / np.sqrt(a * b)],
    )
    assert mixture["rg"] != pytest.approx(sum(w * fit["rg"] for w, fit in zip(weights, fitted)))
    terms[:, 1, :, :] = np.nan
    missing, _ = cohort_first_estimates(terms, factors, weights)
    assert np.isnan(missing["rg"])
    one, _ = cohort_first_estimates(terms, factors, [1.0, 0.0])
    assert one["rg"] == pytest.approx(slopes[0, 2] / np.sqrt(slopes[0, 0] * slopes[0, 1]))
