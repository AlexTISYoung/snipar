"""Whole-chromosome tests using generated SNPs only. No public genotypes required."""
import gzip
import json
import numpy as np
import pytest

from snipar.wfadmix import chromosome as ch


def _inputs(root, n=34):
    rng = np.random.default_rng(717)
    grouped = [("AFR", "YRI"), ("EAS", "CHB"), ("EUR", "CEU")]
    panel, vcf, grid = root / "panel.tsv", root / "input.vcf.gz", root / "plink.map"
    names = [f"fake{i}" for i in range(n*3)]
    with panel.open("w") as f:
        print("sample\tpop\tsuper_pop", file=f)
        for i, person in enumerate(names):
            group, pop = grouped[i // n]
            print(person, pop, group, sep="\t", file=f)
    with gzip.open(vcf, "wt") as f, grid.open("w") as m:
        print("##fileformat=VCFv4.2", file=f)
        print(*"#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split(), *names, sep="\t", file=f)
        for j in range(150):
            p = 16000100 + 3000*j
            print("22", ".", j/2, p, file=m)
            af = np.repeat(rng.permutation([.03, .45, .97]), n)
            gt = rng.binomial(1, af[:, None], (len(names), 2))
            for _ in range(2 if j == 20 else 1):
                print("22", p, ".", "A", "C", 100, "PASS", f"AC={gt.sum()}", "GT",
                      *(f"{a}|{b}" for a,b in gt), sep="\t", file=f)
    return vcf, panel, grid, names


def test_simulate_and_audit_two_phase_conditions(tmp_path):
    vcf, panel, grid, names = _inputs(tmp_path)
    out = tmp_path / "private"
    train, _, donors = ch._split(panel, names, refs=10, families=12, seed=13)
    assert len(set(train) | set(donors.ravel())) == 3 * (10 + 24)
    meta = ch.simulate(vcf, panel, grid, out, refs=10, families=12, seed=13, switch_rate=3.)
    assert meta["filters"]["duplicate_position"] == 1 and meta["markers"] == 149
    assert meta["switch_intervals"] > 0
    assert (out / "reference.vcf.gz").read_bytes() == (out / "discovery.vcf.gz").read_bytes()
    # Match the actual training/prediction workflow, keeping truth out of both.
    ch.train(out, [3])
    genotypes = []
    for cond in ("clean", "switch"):
        raw = out / cond / "statistical.vcf.gz"
        with gzip.open(raw, "rt") as f:
            genotypes.append([[gt.count("1") for gt in line.split()[9:]]
                              for line in f if not line.startswith("#")])
        ch.orient(out, cond)
        ch.infer(out, cond)
        report = ch.audit(out, cond)
        assert report["phase"]["all"]["resolved"] > 0
        assert report["ancestry"]["haplotype_bp_accuracy"] > .6
        # Uncertain origin can exclude a duo in the switched, very sparse grid.
        assert report["inferred"]["pooled"]["families"] == 12 - report["score_counts"]["duos_failing_coverage"]
        if cond == "clean":
            assert report["phase"]["all"]["accuracy_resolved"] == 1.
            assert report["phase"]["all"]["switches_before"] == 0
    assert genotypes[0] == genotypes[1]
    with pytest.raises(ValueError, match="fresh private"):
        ch.simulate(vcf, panel, grid, out, refs=10, families=12)


def test_weighting_and_hard_calls(tmp_path):
    pos = [1, 2, 11]
    names, labels = ["i"], ["X", "Y", "Z"]
    calls = tmp_path / "hard.tsv"
    calls.write_text("chrom\tpos\tsample\thap1\thap2\tconf1\tconf2\n" +
                     "".join(f"22\t{p}\ti\t{a}\tY\tNA\tNA\n" for p, a in zip(pos, labels)))
    pred, conf = ch._load_calls(calls, pos, names, labels)
    truth = pred.copy()
    truth[-1, 0, 1] = 2
    stats = ch._ancestry_accuracy(truth, pred, conf, np.array(pos), np.array([0., .2, 1.]))
    assert stats["haplotype_bp_accuracy"] == pytest.approx(1-.45/2)
    assert stats["confidence_observed"] == 0
    assert stats["high_confidence_accuracy"] is None
    assert stats["boundaries"]["matched"] == 2
    with pytest.raises(ValueError, match="grid mismatch"):
        ch._load_calls(calls, [1, 3, 11], names, labels)


def test_no_replacement_under_small_panel(tmp_path):
    vcf, panel, grid, names = _inputs(tmp_path)
    with pytest.raises(ValueError, match="disjoint panel"):
        ch._split(panel, names, refs=11, families=12, seed=13)


def test_weighted_hmm_vs_exhaustive_paths():
    from itertools import product
    from snipar.wfadmix.learn import _decode

    gt = np.array([[1, 0], [1, 1], [0, 0]], dtype=np.uint8)
    freq = np.array([[.1, .8, .65], [.3, .9, .6], [.63, .13, .5]])
    q = np.array([.22, .34, .44])
    renew = np.array([1., .05, .2])
    mass = np.zeros((3, 2, 3))
    branch = np.zeros(4)
    power = np.array([.15, .55, 1.])
    for path in product(range(3), repeat=6):
        states = np.array(path).reshape(3, 2)
        likelihood, prior = 1., .8
        for j in range(3):
            for copy in range(2):
                source = states[j, copy]
                p = freq[j, source]
                likelihood *= (p if gt[j, copy] else 1-p) ** power[j]
                prior *= renew[j]*q[source] + (1-renew[j])*(source == states[j-1, copy])
        branch[0] += prior * likelihood
        if len(set(path)) == 1:
            prior += .2 / 3
            branch[1+path[0]] += likelihood*.2/3
        mass += np.eye(3)[states] * prior * likelihood
    args = gt[:, None, :], freq, q[None, :], renew, .2
    posterior, mixture = _decode(*args, evidence=power)
    np.testing.assert_allclose(posterior, mass / branch.sum(), atol=1e-6)
    np.testing.assert_allclose(mixture[0], branch / branch.sum(), atol=1e-10)
    for a, b in zip(_decode(*args), _decode(*args, evidence=np.ones(3))):
        np.testing.assert_allclose(a, b, atol=1e-6)
    with pytest.raises(ValueError, match="weight"):
        _decode(*args, evidence=np.array([1., 0., .1]))


def test_discovery_ld_identical_markers_and_window():
    same = np.tile(np.array([0, 1, 0, 1, 0, 1]), (3, 1))
    groups = np.array([0, 0, 0, 1, 1, 1])
    result = ch._ld_weights(same, groups, np.array([1, 10, 20]), np.array([0., .1, .8]))
    np.testing.assert_allclose(result, [.5, .5, 1.])


def test_dispatch_complete_synthetic_workflow(tmp_path):
    vcf, panel, grid, _ = _inputs(tmp_path)
    out = tmp_path / "simulation"
    ch.main(["simulate", "--vcf", str(vcf), "--panel", str(panel), "--map", str(grid),
             "--families", "12", "--refs", "10", "--out", str(out)])
    ch.main(["run", "--k", "3", "--out", str(out)])
    assert {p.stem for p in (out/"aggregate").glob("*.json")} == {
        "clean", "clean_ld", "switch", "switch_ld", "ld", "model", "simulation", "resources"}
    # A new fit can permute labels on an otherwise identical projection grid.
    ld = out / "switch/ld_calls.tsv.gz.json"
    sidecar = json.loads(ld.read_text())
    sidecar["evidence_sha256"] = "0" * 64
    ld.write_text(json.dumps(sidecar))
    with pytest.raises(ValueError, match="LD evidence"):
        ch.audit(out, "switch", label="learn_ld")
    plain = out / "switch/calls.tsv.gz.json"
    ld.write_bytes(plain.read_bytes())
    with pytest.raises(ValueError, match="LD evidence"):
        ch.audit(out, "switch", label="learn_ld")
    model = out / "model/model.npz"
    with np.load(model, allow_pickle=False) as data:
        columns = dict(data)
    np.savez(model, **dict(columns, freq=columns["freq"][:, ::-1]))
    with pytest.raises(ValueError, match="Model changed"):
        ch.audit(out, "switch")
    plain.unlink()
    with pytest.raises(ValueError, match="Missing native projection"):
        ch.audit(out, "switch")
