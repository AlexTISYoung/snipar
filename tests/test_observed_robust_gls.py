"""Dense reference calculations for observed-only robust GWAS coefficient weights."""

import numpy as np
import pytest

from snipar.read.family import observed_robust_plan, TRIO, SIBSHIP, PATERNAL_DUO, MATERNAL_DUO
from snipar.slmm import LinearMixedModel, ObservedRobustGLS


def test_gls_covariate_units_and_offset_with_changing_called_rows(monkeypatch):
    rng = np.random.default_rng(41)
    n = 100
    group = np.repeat([TRIO, PATERNAL_DUO], n // 2)
    x = rng.normal(size=n)
    # Include a design-specific constant which is collinear with the local intercept.
    z = np.column_stack((x, group == TRIO))
    g = rng.integers(3, size=(n, 3, 5)).astype(float)
    y = 3 + .6 * g[:, 0, 0] + x + rng.normal(size=n)
    g[::4, 0, 1] = np.nan
    g[::7, 1, 2] = np.nan
    # The sparse GRM correlates different designs but has diagonal blocks
    # within either design, even after subsetting at a partially called SNP.
    k = np.r_[np.linspace(.8, 1.2, n), np.full(n // 2, .125)]
    a = np.r_[np.arange(n), np.arange(n // 2, n)]
    b = np.r_[np.arange(n), np.arange(n // 2)]
    results = []
    for cov in (z, z * [1.e9, 1.e-9], z + [1.e6, 100.]):
        model = LinearMixedModel(y, ((k, a, b),), (.4, .6), cov, add_intercept=True)
        monkeypatch.setattr(model, '_factor_for_rows', lambda *_: pytest.fail('Diagonal design invoked SuperLU'))
        results.append(ObservedRobustGLS(model, group).fit(g))
    for fit in results[1:]:
        for actual, expected in zip(fit, results[0]):
            np.testing.assert_allclose(actual, expected, rtol=2e-9, atol=1e-10, equal_nan=True)


def test_family_plan_keeps_typed_unphenotyped_sibs_and_separates_founders():
    ped = np.array([('A', 'child1', 'dad', 'missing'), ('A', 'child2', 'dad', 'missing'),
                    ('A', 'dad', '0', '0'), ('A', 'other', 'dad', 'other-mom'),
                    ('B', 'trio', 'father', 'mother'), ('B', 'trio-sib', 'father', 'mother'),
                    ('B', 'father', '0', '0'), ('B', 'mother', '0', '0'),
                    ('C', 'maternal-duo', 'absent', 'mom')])
    samples = np.append(ped[:, 1], 'mom')
    ids = np.array(['maternal-duo', 'trio', 'father', 'child2', 'other', 'mother', 'dad'])
    plan = observed_robust_plan(ped, samples, ids)
    np.testing.assert_array_equal(plan.ids, ['maternal-duo', 'trio', 'child2', 'other'])
    np.testing.assert_array_equal(plan.robust_design, [MATERNAL_DUO, TRIO, SIBSHIP, PATERNAL_DUO])
    np.testing.assert_array_equal(samples[plan.observed[plan.sibling_members]], ['child1', 'child2'])
    assert plan.sibling_targets.tolist() == [2]


@pytest.mark.parametrize('structured', [True, False])
def test_complete_case_meta_gls_matches_dense_direct_contrast(structured):
    rng = np.random.default_rng(721)
    n, loci = 72, 5
    design = np.tile([TRIO, SIBSHIP, PATERNAL_DUO, MATERNAL_DUO], n // 4)
    y, z = rng.normal(size=(2, n))
    g = rng.normal(size=(n, 3, loci))
    g[::7, 0, 1] = np.nan
    g[design == PATERNAL_DUO, 1, 2] = 2.  # Constant parent; transmission remains informative.
    g[design == TRIO, 1, 2] = g[design == TRIO, 2, 2]  # Identical nuisance columns.
    g[design == MATERNAL_DUO, 0, 2] = g[design == MATERNAL_DUO, 1, 2]
    g[:, 0, 3] = g[:, 1, 3]  # No identifiable DGE.
    g[design != SIBSHIP, :, 4] = np.nan  # Only one design contributes.
    if structured:
        families = np.repeat(np.arange(n // 3), 3)
        cov = .3 * (families[:, None] == families) + np.eye(n)
        model = LinearMixedModel(y, (), (.3, 1.), z[:, None], add_intercept=True, family_labels=families)
    else:
        u = rng.normal(size=(n, 5))
        k = u @ u.T / 5
        a, b = np.tril_indices(n)
        cov = .3 * k + np.eye(n)
        model = LinearMixedModel(y, ((k[a, b], a, b),), (.3, 1.), z[:, None], add_intercept=True)
    fit, var, se = ObservedRobustGLS(model, design).fit(g)
    for locus in range(loci):
        weights = []
        for group in (TRIO, SIBSHIP, PATERNAL_DUO, MATERNAL_DUO):
            x = g[:, :3 if group == TRIO else 2, locus]
            use = np.flatnonzero((design == group) & np.isfinite(x).all(axis=1))
            if not len(use):
                continue
            inverse = np.linalg.inv(cov[np.ix_(use, use)])
            nuisance = np.column_stack((np.ones(len(use)), z[use], x[use, 1:]))
            p = inverse - inverse @ nuisance @ np.linalg.pinv(nuisance.T @ inverse @ nuisance) @ nuisance.T @ inverse
            score = p @ x[use, 0]
            info = x[use, 0] @ score
            if info > 1e-8:
                w = np.zeros(n)
                w[use] = score / info
                weights.append(w)
        if not weights:
            assert np.isnan(fit[locus, 0]) and np.isnan(var[locus, 0, 0])
            continue
        w = np.stack(weights)
        a = np.linalg.solve(w @ cov @ w.T, np.ones(len(w)))
        np.testing.assert_allclose(fit[locus, 0], a @ (w @ y) / a.sum(), atol=1e-11)
        np.testing.assert_allclose(var[locus, 0, 0], 1 / a.sum(), atol=1e-11)
        np.testing.assert_allclose(se[locus, 0], 1 / np.sqrt(a.sum()), atol=1e-11)
