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


@pytest.mark.parametrize('joint_model', [False, True])
@pytest.mark.parametrize('covariance_model', ['residual', 'family', 'grm'])
def test_transmission_designs_match_dense_phenotype_weights(covariance_model, joint_model):
    rng = np.random.default_rng(726)
    n, loci = 108, 4
    design = np.tile([SIBSHIP, SIBSHIP, SIBSHIP, TRIO, PATERNAL_DUO, MATERNAL_DUO], n // 6)
    sib = np.flatnonzero(design == SIBSHIP)
    roles = np.full(n, -1)
    roles[sib[::3]], roles[sib[1::3]] = PATERNAL_DUO, MATERNAL_DUO
    eligible = np.flatnonzero(roles >= 0)
    genotypes = rng.normal(size=(n, 3, loci))
    transmissions = rng.normal(size=(len(eligible), 2, loci))
    # Disjoint missingness patterns for the same people in their two fits.
    genotypes[eligible[::4], 1, 1] = np.nan
    transmissions[1::6, 0, 1] = np.nan
    transmissions[..., 2] = np.nan
    genotypes[sib, 1, 3] = np.nan
    joint = np.stack((genotypes[eligible, 0], transmissions[:, 1],
                      rng.normal(size=(len(eligible), loci))), axis=1)
    joint[np.isin(np.arange(len(joint)) % 5, [1, 3]), 2, 1] = np.nan
    joint[..., 2] = np.nan
    z, y = rng.normal(size=(2, n))
    if covariance_model == 'grm':
        u = rng.normal(size=(n, 5))
        k = u @ u.T / 5
        a, b = np.tril_indices(n)
        model = LinearMixedModel(y, ((k[a, b], a, b),), (.3, .9), z[:, None],
                                 add_intercept=True, add_jitter=True)
        cov = .3 * k + (.9 + model.jitter) * np.eye(n)
    else:
        labels = np.arange(n) // 2
        component = .4 if covariance_model == 'family' else 0.
        model = LinearMixedModel(y, (), (component, .9), z[:, None], add_intercept=True,
                                 add_jitter=True, family_labels=labels)
        cov = component * np.equal.outer(labels, labels) + (.9 + model.jitter) * np.eye(n)
    base = ObservedRobustGLS(model, design).fit(genotypes)
    fitted, var, se = ObservedRobustGLS(model, design, roles).fit(
        genotypes, transmissions, sibling_joint=joint if joint_model else None)
    for j in range(loci):
        jointly_called = np.zeros(n, dtype=bool)
        if joint_model:
            jointly_called[eligible] = (np.isfinite(joint[..., j]).all(axis=1) &
                                       np.isfinite(transmissions[..., j]).all(axis=1))
        strata = []
        for group, columns in [(TRIO, 3), (SIBSHIP, 2), (PATERNAL_DUO, 2), (MATERNAL_DUO, 2)]:
            rows = np.flatnonzero((design == group) & ~jointly_called)
            strata.append((rows, genotypes[rows, :columns, j]))
        for group in (PATERNAL_DUO, MATERNAL_DUO):
            role = roles[eligible] == group
            mask = role & ~jointly_called[eligible]
            strata.append((eligible[mask], transmissions[mask, :, j]))
            if joint_model:
                mask = role & jointly_called[eligible]
                strata.append((eligible[mask], joint[mask, :, j]))
        weights = []
        for rows, x in strata:
            valid = np.isfinite(x).all(axis=1)
            rows, x = rows[valid], x[valid]
            if len(rows):
                x = np.column_stack((x, z[rows], np.ones(len(rows))))
                if np.linalg.matrix_rank(x) < x.shape[1]:
                    continue
                vx = np.linalg.solve(cov[np.ix_(rows, rows)], x)
                w = np.zeros(n)
                w[rows] = np.linalg.solve(x.T @ vx, vx.T)[0]
                weights.append(w)
        w = np.stack(weights)
        effect_cov = w @ cov @ w.T
        a = np.linalg.solve(effect_cov, np.ones(len(w)))
        np.testing.assert_allclose(fitted[j, 0], a @ (w @ y) / a.sum(), atol=1e-11)
        np.testing.assert_allclose(var[j, 0, 0], 1 / a.sum(), atol=1e-11)
        np.testing.assert_allclose(se[j, 0], 1 / np.sqrt(a.sum()), atol=1e-11)
        if not joint_model:
            assert var[j, 0, 0] <= base[1][j, 0, 0] + 1e-13
    np.testing.assert_array_equal(fitted[2], base[0][2])
    np.testing.assert_array_equal(var[2], base[1][2])
    if joint_model and covariance_model == 'family':
        # Adjacent markers sometimes have the same partially called families.
        # The grouped multi-RHS solve must equal the individual marker fits.
        repeat = [0, 1, 1, 1, 2, 3, 3]
        actual = ObservedRobustGLS(model, design, roles).fit(
            genotypes[..., repeat], transmissions[..., repeat], joint[..., repeat])
        for repeated, single in zip(actual, (fitted, var, se)):
            np.testing.assert_allclose(repeated, single[repeat], atol=1e-12)


def test_redundant_transmission_contrasts_preserve_estimate_and_uncertainty():
    rng = np.random.default_rng(97)
    n = 60
    genotype = rng.normal(size=(n, 3, 3))
    y = 1.32 * genotype[:, 0, 0] + rng.normal(size=n)
    model = LinearMixedModel(y, (), (.4, .8), add_intercept=True, family_labels=np.arange(n) // 2)
    design = np.full(n, SIBSHIP)
    roles = np.full(n, PATERNAL_DUO)
    # Exact duplication, near anti-parallelism and nearly proportional
    # contrasts can otherwise generate zero SE or very large negative weights.
    transmission = genotype[:, :2].copy()
    transmission[:, 0, 1] = -genotype[:, 0, 1] + 1e-8 * rng.normal(size=n)
    transmission[:, 0, 2] = 1.001 * genotype[:, 0, 2] + 1e-7 * rng.normal(size=n)
    baseline = ObservedRobustGLS(model, design).fit(genotype)
    augmented = ObservedRobustGLS(model, design, roles).fit(genotype, transmission)
    for actual, expected in zip(augmented, baseline):
        np.testing.assert_allclose(actual, expected, atol=1e-13)


def test_balanced_mendelian_siblings_recover_allele_scale_with_parental_effects():
    from itertools import product

    # Enumerate Mendelian copy choices independently of parental genotype,
    # including homozygotes. Keep a father-typed and a mother-typed cohort.
    genotype, transmissions, joint, labels, roles, phenotype = [], [], [], [], [], []
    effect = .37
    for role, father, mother in product([PATERNAL_DUO, MATERNAL_DUO], range(3), range(3)):
        father_haps = np.array([father > 0, father == 2], dtype=int)
        mother_haps = np.array([mother > 0, mother == 2], dtype=int)
        for choices in product(range(2), repeat=4):
            paternal = father_haps[list(choices[:2])]
            maternal = mother_haps[list(choices[2:])]
            child = paternal + maternal
            family = len(labels) // 2
            for i in (0, 1):
                labels.append(family)
                roles.append(role)
                genotype.append([child[i], child.mean(), child.mean()])
                transmissions.append([paternal[i], father] if role == PATERNAL_DUO else [maternal[i], mother])
                other = maternal if role == PATERNAL_DUO else paternal
                joint.append([child[i], transmissions[-1][1], other.mean()])
                phenotype.append(2. + effect * child[i] + .3 * father + .6 * mother + .2 * father * mother)
    gts = np.asarray(genotype)[..., None]
    design = np.full(len(labels), SIBSHIP)
    model = LinearMixedModel(np.array(phenotype), (), (.25, .75), add_intercept=True, family_labels=labels)
    tx = np.array(transmissions)[..., None]
    joint = np.array(joint)[..., None]
    baseline = ObservedRobustGLS(model, design).fit(gts)
    enhanced = ObservedRobustGLS(model, design, np.array(roles))
    marginal = enhanced.fit(gts, tx)
    fit = enhanced.fit(gts, tx, sibling_joint=joint)
    np.testing.assert_allclose([baseline[0][0, 0], marginal[0][0, 0], fit[0][0, 0]], effect, atol=1e-12)
    assert fit[1][0, 0, 0] < marginal[1][0, 0, 0] < baseline[1][0, 0, 0]

    # Express the same per-allele DGE as a common slope on two Mendelian
    # contrasts. Replacing G with their sum removes only linear combinations
    # of the two included nuisance covariates.
    centered = joint.copy()
    t, parent = tx[:, 0], tx[:, 1]
    u = joint[:, 0] - t
    centered[:, 0] = (t - parent / 2.) + (u - joint[:, 2])
    expected = enhanced.fit(gts, tx, sibling_joint=centered)
    for actual, reference in zip(fit, expected):
        np.testing.assert_allclose(actual, reference, atol=1e-12)
