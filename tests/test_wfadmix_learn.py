"""Reference-free component discovery, conditional HMM and strict projection."""
import csv
import gzip
import hashlib
import itertools
import json

import numpy as np
import pytest

from snipar.wfadmix.learn import _decode, fit, project
from snipar.wfadmix.origin import score
from snipar.wfadmix.phase import phase


def _enumerate(gt, f, q, renew, pi):
    """Independent exhaustive path sum for two copies and three markers."""
    m, k = f.shape
    mass = np.zeros((m, 2, k))
    arm = np.zeros(k + 1)
    for states in itertools.product(range(k), repeat=2*m):
        labels = np.array(states).reshape(m, 2)
        likelihood, initial = 1., 1.
        for j in range(m):
            for h in range(2):
                source = labels[j, h]
                likelihood *= f[j, source] if gt[j, h] else 1 - f[j, source]
                initial *= renew[j] * q[source] + (1-renew[j]) * (source == labels[j-1, h])
        prob = likelihood * initial * (1-pi)
        arm[0] += prob
        if len(set(states)) == 1:
            arm[states[0]+1] += likelihood * pi / k
            prob += likelihood * pi / k
        mass += np.eye(k)[labels] * prob
    return mass / arm.sum(), arm / arm.sum()


def test_decode_matches_enumeration_with_two_chromosomes():
    gt = np.array([[1, 0], [1, 1], [0, 0]], dtype=np.uint8)
    freq = np.array([[.1, .8, .65], [.3, .9, .6], [.63, .13, .5]])
    q = np.array([.22, .34, .44])
    renew = np.array([1., .05, 1.])
    exact, branch = _enumerate(gt, freq, q, renew, .2)
    posterior, mixture = _decode(gt[:, None, :], freq, q[None, :], renew, .2)
    np.testing.assert_allclose(posterior, exact, atol=1.e-6)
    np.testing.assert_allclose(mixture[0], branch, atol=1.e-11)


@pytest.fixture
def panel(tmp_path):
    rng = np.random.default_rng(42)
    grid = tmp_path / "map.tsv"
    vcf = tmp_path / "training.vcf"
    ids = tmp_path / "unrelated"
    names = [f"u{i}" for i in range(60)]
    ids.write_text("\n".join(names) + "\n")
    with grid.open("w") as markers, vcf.open("w") as f:
        print("chrom\tpos\tcm", file=markers)
        print(*"#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split(), *names, "extra", sep="\t", file=f)
        for j in range(120):
            chrom, p = j // 60 + 1, j % 60 + 1
            print(chrom, p, p / 10, sep="\t", file=markers)
            probabilities = np.repeat(rng.permutation([.01, .5, .99]), 20)
            h = rng.binomial(1, probabilities[:, None], (60, 2))
            print(chrom, p, ".", "A", "G", ".", "PASS", ".", "GT",
                  *(f"{a}|{b}" for a, b in h), ".|.", sep="\t", file=f)
    return vcf, grid, ids


def test_discover_project_and_retain_one_source(panel, tmp_path):
    vcf, grid, ids = panel
    directory = tmp_path / "model"
    result = fit(vcf, grid, ids, [2, 3], directory, starts=2, iterations=8)
    assert result["k"] == 3
    assert result["validation_people"] == 12
    assert result["sources"] == ["C1", "C2", "C3"]
    # A projected sample need not be represented in the training IDs.
    query = tmp_path / "query.vcf"
    data = []
    for i, line in enumerate(vcf.read_text().splitlines()):
        f = line.split("\t")
        data.append("\t".join(f[:9] + (["x", "y", "z"] if not i else [f[9], f[29], f[49]])))
    query.write_text("\n".join(data) + "\n")
    out = tmp_path / "calls.tsv.gz"
    model = directory / "model.npz"
    project(model, query, grid, out, batch=1)
    with gzip.open(out, "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 360
    labels = {sample: {r["hap1"] for r in rows if r["sample"] == sample}
              for sample in ("x", "y", "z")}
    assert all(len(v) == 1 for v in labels.values())
    assert len(set.union(*labels.values())) == 3
    assert all(r["hap1"] == r["hap2"] for r in rows)
    assert json.loads((tmp_path / "calls.tsv.gz.json").read_text())["samples"] == 3

    query.write_text("\n".join(data[:-2]) + "\n")
    grid.write_text("\n".join(grid.read_text().splitlines()[:-2]) + "\n")
    with pytest.raises(ValueError, match="Projection grid"):
        project(model, query, grid, out)
    result = project(model, query, grid, out, allow_subset=True)
    assert result["chromosomes"]["2"] == {"training": 60, "projected": 58}
    query.write_text(query.read_text().replace("\tA\tG\t", "\tG\tA\t", 1))
    with pytest.raises(ValueError, match="matching coordinates"):
        project(model, query, grid, out, allow_subset=True)


def test_training_rejects_unphased_selected_samples(panel, tmp_path):
    vcf, grid, ids = panel
    ids.write_text(ids.read_text() + "extra\n")
    with pytest.raises(ValueError, match="Missing or unphased"):
        fit(vcf, grid, ids, [3], tmp_path / "model")


def test_misaligned_map_or_invalid_model_parameters(panel, tmp_path):
    vcf, grid, ids = panel
    with pytest.raises(ValueError, match="generations"):
        fit(vcf, grid, ids, [3], tmp_path / "model", generations=-1.)
    grid.write_text(grid.read_text().replace("1\t2\t0.2", "1\t3\t0.2"))
    with pytest.raises(ValueError, match="VCF/map mismatch"):
        fit(vcf, grid, ids, [3], tmp_path / "model")


@pytest.fixture
def learned_family(panel, tmp_path):
    train, grid, ids = panel
    fit(train, grid, ids, [3], tmp_path/"model", starts=1, iterations=3)
    model = tmp_path/"model/model.npz"
    raw = tmp_path/"raw.vcf"
    with raw.open("w") as stream:
        for i, line in enumerate(train.read_text().splitlines()):
            sample = ["x", "m", "f"] if not i else ["1|0", "0|0", "1|1"]
            print(*line.split("\t")[:9], *sample, sep="\t", file=stream)
    ped = tmp_path/"ped.tsv"
    ped.write_text("family\tchild\tparent1\tparent2\trole1\trole2\ty\n"
                   "F\tx\tm\tf\tmother\tfather\t1\n")
    oriented = tmp_path/"phase"
    phase(ped, raw, grid, oriented)
    vcf, calls = oriented/"phased.vcf", tmp_path/"labels.tsv.gz"
    project(model, vcf, grid, calls)
    return dict(families=ped, vcf=vcf, calls=calls, map_path=grid, sources=["C1","C2","C3"],
                phase_dir=oriented, out=tmp_path/"score")


def test_score_identifies_exact_learned_projection(learned_family, tmp_path):
    args = learned_family
    info = json.loads((tmp_path/"labels.tsv.gz.json").read_text())
    files = dict(vcf=args["vcf"], calls=args["calls"], map=args["map_path"], model=tmp_path/"model/model.npz")
    assert info["sha256"] == {k: hashlib.sha256(p.read_bytes()).hexdigest() for k,p in files.items()}
    check = score(**args)["learned_projection"]
    assert check["model_sha256"] == info["sha256"]["model"]
    assert all(info[k] == check[k] for k in ("shrink", "single_prior", "generations", "sources"))


@pytest.mark.parametrize("changed", ["vcf", "map", "calls", "model", "sources"])
def test_reject_inconsistent_learned_projection_before_scoring(learned_family, tmp_path, changed):
    args = learned_family
    if changed == "vcf":
        # Same coordinates, alleles and people, but the opposite child phase.
        project(tmp_path/"model/model.npz", tmp_path/"raw.vcf", args["map_path"], args["calls"])
    elif changed == "map":
        path = args["map_path"]
        path.write_bytes(path.read_bytes().replace(b"\n", b"\r\n"))
    elif changed == "calls":
        path = args["calls"]
        path.write_bytes(gzip.compress(gzip.decompress(path.read_bytes()), mtime=1))
    elif changed == "model":
        meta = tmp_path/"labels.tsv.gz.json"
        info = json.loads(meta.read_text())
        del info["sha256"]["model"]
        meta.write_text(json.dumps(info))
    else:
        args["sources"].append("C4")
    with pytest.raises(ValueError, match="(?i)learned"):
        score(**args)
    assert not (args["out"]/"scores.tsv").exists()


def test_external_lai_does_not_require_projection_hashes(learned_family, tmp_path):
    args = learned_family
    sidecar = tmp_path/"labels.tsv.gz.json"
    sidecar.write_text(json.dumps({"external": True, "sources": args["sources"]}))
    assert "learned_projection" not in score(**args)
    sidecar.unlink()
    assert "learned_projection" not in score(**args)
