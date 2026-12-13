"""Parental sharing and phase probabilities from the same sibling likelihood."""
from itertools import combinations, product
from types import SimpleNamespace

import h5py
import numpy as np
import pytest

from snipar.ibd_hbd import PARTITIONS, infer_hbd_family, partition_prior
from snipar.ibd_hbd_io import options
from snipar.scripts import ibd, family


def enumerate_one_site(observed, prior, freq, error):
    """Independent likelihood over four labelled copies, meioses and input order."""
    target = np.zeros(15)
    for anc, mass in zip(PARTITIONS, prior):
        count = 1 + max(anc)
        for alleles in product(range(2), repeat=count):
            allele_prob = freq ** sum(alleles) * (1. - freq) ** (count - sum(alleles))
            copies = np.asarray(alleles)[list(anc)]
            for i, j, k, l in product(range(2), repeat=4):
                true = copies[[[i, j+2], [k, l+2], [0, 1], [2, 3]]]
                # The input order flips independently for each individual.
                orders = np.asarray(list(product(range(2), repeat=4)))
                displayed = np.where(orders[:, :, None], true[None, :, ::-1], true[None])
                prob = np.prod(np.where(displayed == observed, 1.-error, error), axis=(1, 2))
                prob *= mass * allele_prob / 256.
                a = np.array(anc)
                match = (a[orders[:, 2, None] ^ [0, 1]][:, :, None] ==
                         a[2 + (orders[:, 3, None] ^ [0, 1])][:, None, :]).reshape(-1, 4)
                features = np.column_stack((
                    np.ones(len(prob)), np.full(len(prob), anc[0] == anc[1]),
                    np.full(len(prob), anc[2] == anc[3]), match.sum(axis=1)*.5, match.any(axis=1), match,
                    orders[:, 0] == 0, orders[:, 2] == i, orders[:, 3] == j,
                    orders[:, 1] == 0, orders[:, 2] == k, orders[:, 3] == l,
                ))
                target += prob @ features
    return target[1:] / target[0]


def test_parental_events_match_absolute_transmissions():
    x = np.array([[1, 0], [0, 0], [0, 1], [1, 0]])
    pi = partition_prior(.17, .12, .026)
    expected = enumerate_one_site(x, pi, .31, .013)
    a, e = infer_hbd_family(x[:2, None], [[0, 1]], [.31], [0.], father=x[2:3], mother=x[3:],
                            allele_error=.013, prior=pi, family_posteriors=True)
    np.testing.assert_allclose(np.r_[e.parents[0], e.matches[0], e.phase.ravel()], expected, atol=1.e-7)
    dosage = x.sum(1)
    _, d = infer_hbd_family(dosage[:2, None], [[0, 1]], [.31], [0.], father=dosage[2:3],
                            mother=dosage[3:], allele_error=.013, prior=pi, family_posteriors=True)
    np.testing.assert_allclose(d.parents, e.parents, atol=1.e-7)
    assert not d.matches.size and not d.phase.size


@pytest.mark.parametrize("typed", [(True, True), (True, False), (False, True)])
def test_family_marginals_follow_input_phase_and_child_order(typed):
    rng = np.random.default_rng(13875)
    x = rng.integers(0, 2, (5, 14, 2))
    x[1, 3, :] = -1
    freq = rng.uniform(.1, .9, 14)
    maps = np.cumsum(rng.uniform(0., 6., (2, 14)), axis=1)
    pairs = np.array(list(combinations(range(3), 2)))

    def fit(calls, *, order=np.arange(3), export=True, block=1):
        return infer_hbd_family(calls[order], np.argsort(order)[pairs], freq, maps,
                                father=calls[3] if typed[0] else None, mother=calls[4] if typed[1] else None,
                                family_posteriors=export, block_size=block)
    original = fit(x, export=False)
    joint, post = fit(x)
    for v, w in zip(original, joint):
        np.testing.assert_array_equal(v, w)
    _, perm = fit(x, order=np.array([2, 0, 1]), block=11)
    np.testing.assert_allclose(post.parents, perm.parents, atol=1.e-7)
    np.testing.assert_allclose(post.phase, perm.phase[:, [1, 2, 0]], atol=1.e-7)
    np.testing.assert_allclose(post.matches, perm.matches, atol=1.e-7)
    if all(typed):
        np.testing.assert_allclose(post.parents[:, 2], .5 * post.matches.sum(1), atol=1.e-7)
        assert (post.parents[:, 3] <= 2 * post.parents[:, 2] + 1.e-7).all()
    else:
        assert np.isnan(post.matches).all() and np.isnan(post.parents[:, 2:]).all()
    for i in range(5):
        y = x.copy()
        y[i] = x[i, :, ::-1]
        _, other = fit(y)
        np.testing.assert_allclose(post.parents, other.parents, atol=1.e-7)
        phase = post.phase.copy()
        matches = post.matches.copy().reshape(-1, 2, 2)
        if i < 3:
            phase[:, i, 0] = 1 - phase[:, i, 0]
        else:
            phase[:, :, i-2] = 1 - phase[:, :, i-2]
            matches = np.flip(matches, axis=i-2)
        np.testing.assert_allclose(phase, other.phase, atol=1.e-7)
        np.testing.assert_allclose(matches.reshape(-1, 4), other.matches, atol=1.e-7)
    for role in (0, 1):
        assert np.isnan(post.parents[:, role]).all() == (not typed[role])
        assert np.isnan(post.phase[:, :, 1+role]).all() == (not typed[role])


def test_nonidentifiable_and_empty_inputs():
    x = np.ones((2, 1, 2))
    with pytest.raises(ValueError, match="genotyped parent"):
        infer_hbd_family(x, [[0, 1]], [.2], [0.], family_posteriors=True)
    _, post = infer_hbd_family(x, [[0, 1]], [.2], [0.], father=x[0], mother=x[1], family_posteriors=True)
    np.testing.assert_allclose(post.phase, .5)
    for mode in (False, "auto"):
        with pytest.raises(ValueError, match="requires --hbd"):
            options(SimpleNamespace(hbd=mode, family_posteriors=True))


def test_log_family_projection_and_unrelated_limit(monkeypatch):
    import snipar.ibd_hbd as model
    rng = np.random.default_rng(234)
    family_calls = rng.integers(0, 2, (6, 5, 2))
    maps = np.array([[0., .01, .3, .32, .36], [0., 0., .32, .5, 1.]])
    args = (family_calls[:4], [[0, 3], [2, 1]], np.full(5, .4), maps)
    opt = dict(father=family_calls[4], mother=family_calls[5], family_posteriors=True)
    _, outbred = infer_hbd_family(*args, prior=partition_prior(0., 0., 0.), **opt)
    np.testing.assert_array_equal(outbred.parents, 0.)
    np.testing.assert_array_equal(outbred.matches, 0.)
    _, expected = infer_hbd_family(*args, **opt)
    original = model._smooth
    monkeypatch.setattr(model, "_smooth", lambda *a: original(*a[:-1], True))
    _, stable = infer_hbd_family(*args, **opt)
    for x, y in zip(expected, stable):
        np.testing.assert_allclose(x, y, atol=1.e-7)


@pytest.mark.parametrize("script,phased", [(ibd, True), (family, False)])
def test_family_hdf5(tmp_path, script, phased):
    # Three children. The father's first and mother's second copy share an
    # ancestral tract. The second child has the opposite input orientation.
    n = 601
    a, b, c, d = np.random.default_rng(2194).integers(0, 2, (4, n))
    d[200:401] = a[200:401]
    calls = [(a, c), (d, b), (a, d), (a, b), (c, d), (b, d), (a, c), (a, b), (b, d), (a, c)]
    people = "x y z f m u v g r s"
    ped = tmp_path / "ped"
    ped.write_text("FID IID FATHER_ID MOTHER_ID\n1 x f m\n1 y f m\n1 z f m\n"
                   "2 u g absent\n2 v g absent\n3 r missing1 missing2\n3 s missing1 missing2\n")
    vcf, ref, grid = (tmp_path / k for k in ("test.vcf", "ref", "map"))
    pos = np.arange(n)*5000+21000000
    grid.write_text(f"pposition gposition\n{pos[0]} 0\n{pos[-1]} 9\n")
    with vcf.open("w") as out, ref.open("w") as panel:
        out.write("##fileformat=VCFv4.2\n##contig=<ID=22>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(people.split()) + "\n")
        panel.write("CHR BP A1 A2 AF WEIGHT\n")
        for j, bp in enumerate(pos):
            print(22, bp, f"s{j}", "A", "C", ".", "PASS", ".", "GT",
                  *(f"{u[j]}|{v[j]}" for u, v in calls), sep="\t", file=out)
            print(22, bp, "C", "A", .5, 1., file=panel)
    args = ["--vcf", str(vcf), "--pedigree", str(ped), "--map", str(grid), "--threads", "1",
            "--ibd-reference", str(ref), "--hbd", "--family-posteriors",
            "--min_maf", "0", "--no-quality-filter", "--p_error", ".001", "--out", str(tmp_path / "run@")]
    if script is family:
        args.append("--ibd")
    if not phased:
        args.append("--unphased-ibd")
    script.main(script.parser.parse_args(args))
    with h5py.File(tmp_path / "run22.ibd.posterior.hdf5") as h:
        assert len(h["hbd/families"]) == 2  # imputation, excludes fully typed families
        typed = h["hbd/typed"]
        ids = typed["ids"][:].astype(str)
        assert len(ids) == 2
        k = np.flatnonzero(ids[:, 5] == "m").item()
        np.testing.assert_array_equal(ids[k], ["x","y","z","","f","m"])
        assert np.isnan(typed["parents"][1-k, :, 1:]).all()
        if not phased:
            assert set(typed.keys()) == {"ids", "parents"}
            return
        post = typed["phase"][k]
        assert np.isnan(post[:, 3]).all() and np.isnan(typed["phase"][1-k, :, :, 2]).all()
        np.testing.assert_allclose(post[100, :3], [[1,1,1], [0,0,0], [1,1,0]], atol=.02)
        np.testing.assert_allclose(typed["matches"][k, 300], [0.,1.,0.,0.], atol=.01)
        np.testing.assert_allclose(typed["parents"][k, 300], [0.,0.,.5,1.], atol=.01)
        assert typed["parents"][k, 100, 2] < .01
