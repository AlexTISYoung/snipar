"""The observed-family GWAS contrasts and the two GRDR matrix constructions."""
import itertools

import numpy as np
import pytest

from snipar.rdr_ibd import Family, Intervals
from snipar.rdr_snp_matrices import FamilyRoster, _features


def example(tmp_path):
    groups = [(0, 2), (1, 3), (2, 3), (1, 1), (2, 1), (0, 2)]
    rng = np.random.default_rng(347)
    loci = 47
    pedigree = tmp_path / "relatives.tsv"
    calls, references, weights, rosters, oriented = {}, [], [], [], []
    mask = {"1": Intervals([(0, loci, 0)])}
    with pedigree.open("w") as out:
        print("family_id", "child_id", "mother_id", "father_id", "block_id", sep="\t", file=out)
        for a, (typed, k) in enumerate(groups):
            family = "f" + str(a)
            kids = [f"{a}kid{i}" for i in range(k)]
            parents = [f"{a}parent{i}" for i in range(2)]
            par = rng.integers(0, 2, (2, loci, 2))
            for j in range(typed):
                calls[parents[j]] = par[j]
            transmissions = np.empty((k, loci, 2))
            origins = {}
            for i, kid in enumerate(kids):
                print(family, kid, *parents, family, sep="\t", file=out)
                for j in range(2):
                    copy = rng.integers(0, 2, loci)
                    transmissions[i, :, j] = par[j, np.arange(loci), copy]
                side = rng.integers(0, 2, loci)
                calls[kid] = np.where(side[:, None], transmissions[i, :, ::-1], transmissions[i])
                if typed == 1:
                    origins[kid, parents[0], "1"] = Intervals([(m, m + 1, s) for m, s in enumerate(side)])
                    oriented.append(transmissions[i, :, 0])
            # Exactly the four reference choices in the observed robust design.
            centering = np.empty((2, loci))
            for j in range(2):
                centering[j] = par[j].mean(axis=1) if j < typed else transmissions[:, :, j].mean(axis=0)
            ref = transmissions.sum(axis=2) - centering.sum(axis=0)
            references.append(ref)
            # Compute the same signed weights via haplotype IBD, evaluating a
            # known allele function on each labelled chromosome copy.
            obj = Family(family, kids, parents, family, parents[:typed], origins, mask, loci, "strict")
            encoded = np.zeros_like(ref)
            for person, side in itertools.product(kids + parents[:typed], (0, 1)):
                for left, right, coef, _ in obj.coeff(person, side, "1", 0, loci):
                    sl = slice(int(left), int(right))
                    encoded[:, sl] += coef[:, None] * calls[person][sl, side]
            weights.append(encoded)
            rosters.append(kids)
    roster = FamilyRoster(list(calls), pedigree)
    dosage = np.stack([a.sum(axis=1) for a in calls.values()], axis=1)
    freq = dosage.mean(axis=1) / 2
    assert np.all((freq > 0) & (freq < 1))
    x, z, _ = _features(dosage, freq, roster, np.stack(oriented, axis=1))
    return x.T, z.T, np.vstack(weights), np.vstack(references), freq, rosters


def test_family_gwas_to_snp_and_segment_loadings(tmp_path):
    x, z, copy_weights, robust, freq, rosters = example(tmp_path)
    np.testing.assert_allclose(copy_weights, robust, atol=1e-12)
    np.testing.assert_allclose(z * np.sqrt(2 * freq * (1 - freq)), robust, atol=2e-7)
    x, z = x.astype(float), z.astype(float)
    k, q = x @ x.T / x.shape[1], z @ z.T / x.shape[1]
    contrasts = []
    f = np.cumsum([0] + [len(r) for r in rosters])
    for lo, hi in zip(f[:-1], f[1:]):
        for i in range(lo + 1, hi):
            contrasts.append(np.eye(len(z))[lo] - np.eye(len(z))[i])
    t = np.asarray(contrasts)
    np.testing.assert_allclose(t @ k @ t.T, t @ q @ t.T, atol=6e-7)
    # Two complete unparented sibships. The four pair contributions reduce to
    # the product regression, through the origin, on genotype differences.
    i, j = np.arange(2), np.arange(len(z) - 2, len(z))
    y = np.random.default_rng(99).normal(size=len(z))
    pair = np.ix_(i, j)
    delta = np.array([1.0, -1.0])
    dk = delta @ k[pair] @ delta
    assert abs(dk) > 1.0e-3
    np.testing.assert_allclose(q[pair], dk / 4 * np.outer(delta, delta), atol=2e-7)
    denom = np.sum(q[pair] * k[pair])
    assert denom == pytest.approx(np.square(q[pair]).sum(), abs=2e-7)
    num = y[i] @ q[pair] @ y[j]
    assert num == pytest.approx((y[i] @ delta) * (y[j] @ delta) * dk / 4, abs=1e-7)
    # A full set of mixed families has no such numerical denominator identity.
    eligible = np.zeros_like(k, bool)
    for ii, jj in itertools.combinations(range(len(rosters)), 2):
        eligible[f[ii] : f[ii + 1], f[jj] : f[jj + 1]] = True
    assert abs(np.sum((q * (k - q))[eligible])) > 1.0e-4
    # Multiplying unnormalised association scores, also with precision weights.
    for ii, jj in itertools.combinations(range(len(rosters)), 2):
        a, b = slice(f[ii], f[ii + 1]), slice(f[jj], f[jj + 1])

        def weight(ys):
            return np.linalg.solve(0.7 * np.eye(len(ys)) + 0.3, ys)

        ya, yb = weight(y[a]), weight(y[b])
        left = (z[a].T @ ya) @ (z[b].T @ yb) / z.shape[1]
        assert left == pytest.approx(ya @ q[a, b] @ yb, abs=1.0e-12)


def test_complete_trio_projection_is_invariant():
    rng = np.random.default_rng(1007)
    n, m = 180, 73
    h = rng.normal(size=(n, m))
    x = h + rng.normal(size=(n, m))
    k, q = x @ x.T, (x - h) @ (x - h).T
    ix = np.triu_indices(n, 1)
    nuisance = np.column_stack((np.ones(len(ix[0])), (h @ h.T)[ix], (x @ h.T + h @ x.T)[ix]))

    def residual(a):
        return a[ix] - nuisance @ np.linalg.lstsq(nuisance, a[ix], rcond=None)[0]

    np.testing.assert_allclose(residual(k), residual(q), atol=1.0e-12)


def test_two_family_projection_and_efficiency():
    """Enumerate two independent segregation orbits, keeping references fixed."""
    from itertools import product

    rng = np.random.default_rng(1403)

    def orbit(n):
        # The unobserved side permutes the k transmissions. The typed side
        # is a fair draw at a heterozygote for each child.
        u = np.eye(n)
        G = np.stack([v + side for side in u for v in map(np.array, product([0.0, 1.0], repeat=n))])
        H = np.full(n, 0.5 + 1.0 / n)
        np.testing.assert_allclose(G.mean(0), H)
        return G, G - H

    ga, za = orbit(2)
    gb, zb = orbit(3)
    r = np.einsum("ai,bj->abij", ga, gb)
    q = np.einsum("ai,bj->abij", za, zb)

    def project(x):
        return x - x.mean(0, keepdims=True) - x.mean(1, keepdims=True) + x.mean((0, 1), keepdims=True)

    np.testing.assert_allclose(q, project(r), atol=2e-15)
    for axis in [0, 1]:
        np.testing.assert_allclose(q.mean(axis), 0, atol=2e-15)
    va, vb = (0.7 * np.eye(k) + 0.3 for k in (2, 3))
    a = np.linalg.inv(va) @ q @ np.linalg.inv(vb)

    def information(x):
        response = np.sum(x * r)
        var = np.sum(x * (va @ x @ vb))
        return response**2 / var

    np.testing.assert_allclose(information(a), np.sum(a * q))
    assert information(a) > information(q)
    for _ in range(8):
        assert information(a) > information(a + project(rng.normal(size=a.shape)))
    # Partial data at one family destroy the simple realized sum-of-squares
    # identity, while the orbit expectations still agree.
    assert not np.allclose(q * r, q * q)
    np.testing.assert_allclose((q * r).mean(axis=(0, 1)), (q * q).mean(axis=(0, 1)))
