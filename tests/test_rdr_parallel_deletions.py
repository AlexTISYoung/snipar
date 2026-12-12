import csv
import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from scipy import sparse
from scipy.stats import norm, t

from snipar.rdr_power import cli, deletions, working_ibd


@pytest.fixture(scope="module")
def fixture(tmp_path_factory):
    from snipar.rdr_reml_grm import build
    from snipar.scripts.rdr import main as rdr
    from test_rdr import check

    root = tmp_path_factory.mktemp("mixed")
    check(root, nclans=48)
    (root/"hbd").write_text("id\tchrom\tstart_cm\tend_cm\n")
    build(root/"gen", root/"seg", root/"mask", root/"hbd", root/"grm.npz")
    rdr(["design", "--pedigree", str(root/"ped"), "--genotyped", str(root/"gen"),
         "--segments", str(root/"seg"), "--origins", str(root/"orig"), "--mask", str(root/"mask"),
         "--origin-policy", "fallback", "--origin-resolved", "--out", str(root/"origin.sqlite")])
    return ["--design", str(root/"origin.sqlite"), "--grm", str(root/"grm.npz"),
            "--phenotypes", str(root/"ph"), "--covariates", "age", "--jackknife-groups", "3"]


def test_working_interval_default_and_explicit_jackknife(fixture, tmp_path, monkeypatch):
    real = cli.estimate
    calls = []

    def count(*args, **kwargs):
        calls.append(len(args[4]))
        return real(*args, **kwargs)

    monkeypatch.setattr(cli, 'estimate', count)

    def fit(name, options):
        prefix = tmp_path/name
        cli.main([*options, '--out', str(prefix)], joint12=True)
        with prefix.with_suffix('.estimates.tsv').open() as stream:
            return next(row for row in csv.DictReader(stream, delimiter='\t') if row['method'] == 'joint12')

    primary = fit('primary', fixture[:-2])
    assert len(calls) == 1 and primary['jackknife_se'] == ''
    assert primary['interval_method'] == 'working' and primary['interval_se'] == primary['working_se']
    h2 = float(primary['h2'])
    assert float(primary['upper_95'])-h2 == pytest.approx(norm.ppf(.975)*float(primary['working_se']))
    both = fit('sensitivity', fixture)
    assert len(calls) == 5 and both['jackknife_se']
    assert both['lower_95'] == primary['lower_95']
    grouped = fit('grouped', [*fixture, '--interval-se', 'jackknife'])
    assert grouped['h2'] == primary['h2']
    assert grouped['interval_method'] == 'jackknife' and grouped['interval_se'] == grouped['jackknife_se']
    assert h2-float(grouped['lower_95']) == pytest.approx(t.ppf(.975, 2)*float(grouped['jackknife_se']))


@pytest.mark.parametrize("extra", [[], ["--origin-resolved", "--ibd-working-weights", "--ibd-se-probes", "16"]])
def test_native_parallel_reports(fixture, tmp_path, monkeypatch, extra):
    real = cli.estimate
    monkeypatch.setattr(cli, "worker_count", lambda requested, *_: requested)
    for n in (1, 2):
        sizes = []
        active = peak = 0
        lock = threading.Lock()
        gate = threading.Barrier(2)

        def observed(*args, **kwargs):
            nonlocal active, peak
            with lock:
                sizes.append(len(args[4]))
                calls = len(sizes)
                active += 1
                peak = max(peak, active)
            try:
                if n == 2 and calls in (2, 3):
                    assert not args[1]["q"].flags.writeable
                    r_mat = args[3]["R"]
                    r_buf = r_mat if isinstance(r_mat, np.ndarray) else r_mat.data
                    assert not r_buf.flags.writeable
                    assert not args[9][0].data.flags.writeable
                    gate.wait(timeout=15)
                return real(*args, **kwargs)
            finally:
                with lock:
                    active -= 1

        monkeypatch.setattr(cli, "estimate", observed)
        optional = [] if n == 1 else ["--jackknife-workers", str(n)]
        cli.main([*fixture, *extra, *optional, "--save-jackknife-components", "--out", str(tmp_path/str(n))], joint12=True)
        assert len(sizes) == 4 and sizes.count(max(sizes)) == 1
        assert peak == n
    for suffix in ("qc.json", "estimates.tsv"):
        assert (tmp_path/("1."+suffix)).read_bytes() == (tmp_path/("2."+suffix)).read_bytes()
    qc = json.loads((tmp_path/"2.qc.json").read_text())
    assert len(qc["jackknife_h2"]["joint12_no_raw_tt"]) == 3
    assert len(qc["jackknife_assignment_sha256"]) == 64
    for i, fit in enumerate(qc["jackknife_component_fits"]):
        assert fit["group"] == i and fit["n"] == qc["people"] - qc["jackknife_group_sizes"][i]
        assert fit["vp"] > 0
        weights = fit["weights"]["joint12"]
        combined = sum(w * fit["components"][k] for k, w in weights.items())
        np.testing.assert_allclose(combined, qc["jackknife_h2"]["joint12"][i], atol=2e-8)
    if extra:
        assert len(qc["jackknife_h2"]["joint12_origin"]) == 3


@pytest.mark.parametrize("failure", ["", "exception", "removed_component", "changed_score_bank"])
def test_ordered_failures_and_conditional_methods(fixture, tmp_path, monkeypatch, failure):
    monkeypatch.setattr(cli, "worker_count", lambda requested, *_: requested)
    errors = []
    for n in (1, 2):
        full_ids = []

        def fitted(*args, **kwargs):
            ids = args[4]
            full = not full_ids
            if full:
                full_ids.extend(ids)
            designated = full_ids[0] not in ids
            if failure == "exception" and not full:
                raise ValueError("designated omission" if designated else "other omission")
            fits = {} if designated and failure == "removed_component" else {"rdr_fisher": {}}
            row = dict(h2=float(len(ids)), additive_variance=1., working_se=.2, weights={"a": 1.})
            res = {}
            if not designated:
                row["weights"]["trio_trio"] = 0.
                res["joint12_no_raw_tt"] = dict(row, h2=-.25)
            res["joint12"] = row
            return res, {"working_component_diagnostics": {"converged_components": {"fits": fits}},
                         "sibling_pairs": 3, "duo_trio_first_stage": {}}

        monkeypatch.setattr(cli, "estimate", fitted)
        args = [*fixture, "--jackknife-workers", str(n), "--out", str(tmp_path/str(n))]
        if failure == "changed_score_bank":
            args.append("--ibd-working-weights")
        if failure:
            with pytest.raises(ValueError) as exc:
                cli.main(args, joint12=True)
            errors.append(str(exc.value))
            assert not (tmp_path/f"{n}.qc.json").exists()
        else:
            cli.main(args, joint12=True)
    if failure:
        assert errors[0] == errors[1]
        assert {"exception": "designated omission", "removed_component": "converged REML component",
                "changed_score_bank": "changed the joint12 score bank"}[failure] in errors[0]
    else:
        q = (tmp_path/"1.qc.json").read_bytes()
        assert q == (tmp_path/"2.qc.json").read_bytes()
        h = json.loads(q)["jackknife_h2"]["joint12_no_raw_tt"]
        assert len(h) == 3 and h.count(-.25) == 2 and max(h) > 0


def test_worker_limits(monkeypatch):
    psutil = pytest.importorskip("psutil")
    threadpoolctl = pytest.importorskip("threadpoolctl")
    from snipar import resources

    gib = deletions.GIB
    monkeypatch.setattr(deletions, "process_peak_bytes", lambda: 2*gib)
    monkeypatch.setattr(resources, "available_cpus", lambda: 10)
    monkeypatch.setattr(resources, "get_memory_budget", lambda: 60*gib)
    monkeypatch.setattr(deletions.os, "sched_getaffinity", lambda _: set(range(9)), raising=False)
    monkeypatch.setattr(threadpoolctl, "threadpool_info", lambda: [{"user_api": "blas", "num_threads": 2}])
    assert deletions.worker_count(12, 8, None) == 4
    monkeypatch.setattr(resources, "get_memory_budget", lambda: 8*gib)
    assert deletions.worker_count(12, 8, None) == 3
    rss = psutil.Process().memory_info().rss
    assert deletions.worker_count(12, 8, 5+rss/gib) == 1
    monkeypatch.setattr(threadpoolctl, "threadpool_info", lambda: [])
    assert deletions.worker_count(12, 8, None) == 1


def test_worker_limits_without_optional_deps(monkeypatch):
    import sys

    for missing in ("threadpoolctl", "psutil"):
        with monkeypatch.context() as scoped:
            scoped.setitem(sys.modules, missing, None)
            assert deletions.worker_count(12, 4, None) == 1


def test_resume_interrupted_rosters(fixture, tmp_path, monkeypatch):
    from pathlib import Path

    actual = cli.estimate
    prefix = tmp_path/"resumed"
    cache = tmp_path/"checkpoints"
    flags = [*fixture, "--fit-checkpoints", str(cache), "--out", str(prefix)]
    calls = []

    def interrupted(*args, **kwargs):
        calls.append(len(args[4]))
        if len(calls) == 3:
            raise RuntimeError("worker interrupted")
        return actual(*args, **kwargs)

    monkeypatch.setattr(cli, "estimate", interrupted)
    with pytest.raises(RuntimeError, match="worker interrupted"):
        cli.main(flags, joint12=True)
    folder, = (p for p in cache.iterdir() if p.is_dir())
    assert sorted(p.stem for p in folder.glob("*.json")) == ["delete-0", "full"]

    def counted(*args, **kwargs):
        calls.append(len(args[4]))
        return actual(*args, **kwargs)

    monkeypatch.setattr(cli, "estimate", counted)
    monkeypatch.setattr(cli, "worker_count", lambda requested, *_: requested)
    calls.clear()
    cli.main([*flags, "--jackknife-workers", "2", "--save-jackknife-components"], joint12=True)
    assert len(calls) == 2
    reference = tmp_path/"reference"
    cli.main([*fixture, "--save-jackknife-components", "--out", str(reference)], joint12=True)
    for suffix in (".qc.json", ".estimates.tsv"):
        assert Path(str(reference)+suffix).read_bytes() == Path(str(prefix)+suffix).read_bytes()

    calls.clear()
    broken = folder/"delete-1.json"
    broken.write_bytes((folder/"delete-0.json").read_bytes())
    cli.main(flags, joint12=True)
    assert len(calls) == 1
    calls.clear()
    cli.main(flags, joint12=True)
    assert calls == []

    # A byte change in a different input at the same path must select a new namespace.
    phenotypes = tmp_path/"phenotypes.tsv"
    original = Path(fixture[fixture.index("--phenotypes")+1]).read_bytes()
    phenotypes.write_bytes(original)
    new_flags = flags.copy()
    new_flags[new_flags.index("--phenotypes")+1] = str(phenotypes)
    cli.main(new_flags, joint12=True)
    assert calls == []
    phenotypes.write_bytes(original+b"\n")
    cli.main(new_flags, joint12=True)
    assert len(calls) == 4
    calls.clear()
    cli.main([*new_flags, "--sib-working", ".3", ".2", ".5"], joint12=True)
    assert len(calls) == 4


def test_checkpoint_rejects_changed_input(tmp_path):
    from argparse import Namespace
    from snipar.rdr_power.fit_checkpoint import FitCheckpoints

    db = tmp_path/"design.sqlite"
    db.write_bytes(b"one")
    ck = FitCheckpoints(Namespace(design=db, fit_checkpoints=tmp_path/"saved"), True)

    def change():
        db.write_bytes(b"updated input")
        return [{}, {}]

    with pytest.raises(RuntimeError, match="inputs changed"):
        ck.fit("full", change)
    assert not (ck.folder/"full.json").exists()


def test_sparse_arnoldi_workspace_is_serial(monkeypatch):
    active = peak = 0
    guard = threading.Lock()

    def eigsh(*args, **kwargs):
        nonlocal active, peak
        with guard:
            active += 1
            peak = max(active, peak)
        time.sleep(.02)
        with guard:
            active -= 1
        return np.array([1.])

    monkeypatch.setattr(working_ibd, "eigsh", eigsh)
    model = object.__new__(working_ibd.IBDCovariance)
    model.n = 385
    model.kinship = model.family_kernel = sparse.eye(model.n, format="csr")
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(model.ensure_psd, [[1., 0., .1]]*2))
    assert peak == 1
