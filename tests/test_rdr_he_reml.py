import csv
import hashlib
import json
import math
import sqlite3

import numpy as np
import pytest

from snipar.rdr_power import cli
from snipar.rdr_power.he_reml import COMPARISONS, NATIVE, read_fixed


@pytest.fixture
def mixed(tmp_path):
    from snipar.rdr_reml_grm import build
    from test_rdr import check
    check(tmp_path, nclans=48)
    (tmp_path / "hbd").write_text("id\tchrom\tstart_cm\tend_cm\n")
    build(tmp_path/"gen", tmp_path/"seg", tmp_path/"mask", tmp_path/"hbd", tmp_path/"grm.npz")
    return ["--design", str(tmp_path/"out"), "--grm", str(tmp_path/"grm.npz"),
            "--phenotypes", str(tmp_path/"ph"), "--covariates", "age", "--jackknife-groups", "3",
            "--ibd-working-weights"]


def run(root, stem, args):
    cli.main([*args, "--out", str(root/stem)], joint12=True)
    with (root/(stem + ".estimates.tsv")).open() as stream:
        rows = {r["method"]: r for r in csv.DictReader(stream, delimiter="\t")}
    return rows, json.loads((root/(stem + ".qc.json")).read_text())


def manifest(path, weights):
    path.write_text(json.dumps({"denominator": "qr", "weights": weights}))
    return read_fixed(path, "qr")


def test_working_and_signed_fixed_full_and_deleted(tmp_path, mixed, monkeypatch):
    old_rows, old = run(tmp_path, "old", mixed)
    assert "he_reml_comparisons" not in old["working_component_diagnostics"]
    fixed = {"sibling_reml": 1.11, "trio_reml": -.19, "sib_duo": -.04,
             "duo_duo": .08, "duo_trio": .04}
    fixed_method = "sibling_trio_one_parent"
    file = tmp_path/"weights.json"
    manifest(file, {fixed_method: fixed})
    seen = []
    original = cli.estimate
    def record(*args, **kwargs):
        result, qc = original(*args, **kwargs)
        seen.append((result, qc))
        return result, qc
    monkeypatch.setattr(cli, "estimate", record)
    rows, qc = run(tmp_path, "optional", [*mixed, "--he-reml-comparisons", "--he-reml-fixed-weights", str(file)])
    assert len(seen) == 4
    assert {k:v for k,v in rows.items() if k in old_rows} == old_rows
    for key in ("components", "reference_variance", "pair_counts", "jackknife_failures"):
        assert qc[key] == old[key]
    assert {k:v for k,v in qc["jackknife_h2"].items() if k in old_rows} == old["jackknife_h2"]
    checks = qc["working_component_diagnostics"]["he_reml_comparisons"]
    assert checks["fixed_manifest"]["sha256"] == hashlib.sha256(file.read_bytes()).hexdigest()
    assert not checks["unavailable"]
    assert len(checks["fits"]) == len(COMPARISONS) + 1
    for group, (estimates, item) in enumerate(seen, start=-1):
        info = item["working_component_diagnostics"]["ibd_working_weights"]
        gram = np.asarray(info["trace_gram"])
        vp = item["reference_variance"]
        labels = info["trace_labels"]
        for entry, fields in COMPARISONS.items():
            keys = [NATIVE.get(k,k) for k in fields]
            index = [labels.index(k) for k in keys]
            slopes = np.array([item["components"][k] for k in keys])
            methods = ["he_reml_"+entry]
            if entry == fixed_method:
                methods.append(methods[0]+"_fixed")
            for method in methods:
                if method.endswith("_fixed"):
                    w = np.array([fixed[k] for k in fields])
                else:
                    # Every direct class has unit response. Solve the ordinary constrained
                    # GLS system independently, using the full-phenotype denominator trace.
                    a = np.eye(len(labels))[index]
                    a[:, -1] = -item["h_pilot"]
                    raw = np.linalg.solve(a @ gram @ a.T, np.ones(len(index)))
                    w = raw / raw.sum()
                row = estimates[method]
                np.testing.assert_allclose([row["weights"][k] for k in keys], w, atol=1e-9)
                h = float(w @ slopes)
                np.testing.assert_allclose(row["h2"], h, atol=1e-10)
                np.testing.assert_allclose(row["additive_variance"], h*vp, atol=1e-10)
                d = np.zeros(len(labels))
                d[index], d[-1] = w, -h
                np.testing.assert_allclose(row["working_se"], np.sqrt(2*d@gram@d)/vp, atol=1e-9)
                if group >= 0:
                    assert qc["jackknife_h2"][method][group] == pytest.approx(h)
                    assert checks["delete_group_weights"][str(group)][method] == row["weights"]
        assert estimates["he_reml_sibling"]["h2"] == pytest.approx(item["components"]["sibship_fisher"])
        assert estimates["he_reml_sibling_trio"]["working_se"] == pytest.approx(
            estimates["existing_no_simple_he"]["working_se"])
    for name in checks["fits"]:
        groups = np.array(qc["jackknife_h2"][name])
        assert float(rows[name]["jackknife_se"]) == pytest.approx(np.std(groups)*np.sqrt(2))


def test_missing_class_identified_on_full_and_single_deletion(tmp_path, mixed, monkeypatch):
    with sqlite3.connect(tmp_path/"out") as conn:
        conn.execute("DELETE FROM cross_pairs WHERE channel = 2")
    original = cli.estimate
    calls = 0
    def remove_one(*args, **kwargs):
        nonlocal calls
        result, qc = original(*args, **kwargs)
        calls += 1
        if calls == 3:
            del result["he_reml_sibling_trio"]
        return result, qc
    monkeypatch.setattr(cli, "estimate", remove_one)
    rows, qc = run(tmp_path, "missing", [*mixed, "--he-reml-comparisons"])
    note = qc["working_component_diagnostics"]["he_reml_comparisons"]
    assert note["unavailable"]["he_reml_sibling_one_parent"] == {"missing_components":["sib_duo"]}
    assert "he_reml_sibling_one_parent" not in rows
    assert note["delete_group_weights"]["1"]["he_reml_sibling_trio"] is None
    assert qc["jackknife_h2"]["he_reml_sibling_trio"][1] is None
    assert rows["he_reml_sibling_trio"]["jackknife_se"] == ""
    assert float(rows["he_reml_sibling"]["jackknife_se"]) > 0
    assert float(rows["joint12"]["jackknife_se"]) > 0


@pytest.mark.parametrize("weights", [
    {}, {"unknown":{"x":1}}, {"sibling":{}}, {"sibling":{"sibling_reml":.9}},
    {"sibling":{"sibling_reml":True}}, {"sibling":{"sibling_reml":math.nan}},
    {"sibling": {"sibling_reml": 1, "other": 0}},
])
def test_invalid_manifest(tmp_path, weights):
    with pytest.raises(ValueError):
        manifest(tmp_path/"w", weights)


def test_manifest_denominator_digest_and_duplicate_keys(tmp_path):
    file = tmp_path/"w"
    valid = manifest(file, {"sibling":{"sibling_reml":1}})
    assert valid["sha256"] == hashlib.sha256(file.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="denominator"):
        read_fixed(file, "q2")
    file.write_text('{"denominator":"qr","weights":{"sibling":{"sibling_reml":0.0,"sibling_reml":1.0}}}')
    with pytest.raises(ValueError, match="Duplicate"):
        read_fixed(file, "qr")


def test_parallel_shared_budget_and_named_comparisons(tmp_path, mixed, monkeypatch):
    from contextlib import contextmanager
    from threading import Barrier, Lock, current_thread, main_thread
    from snipar import resources
    from snipar.rdr_power import contrast

    fixed = tmp_path/"fixed.json"
    manifest(fixed, {"sibling_one_parent": {"sibling_reml": 1.02, "sib_duo": -.05,
                                             "duo_duo": .01, "duo_trio": .02}})
    args = [*mixed, "--he-reml-comparisons", "--he-reml-fixed-weights", str(fixed)]
    reference, qc = run(tmp_path, "serial", args)
    monkeypatch.setattr(cli, "worker_count", lambda requested, *_: requested)
    monkeypatch.setattr(contrast, "use_dense_pilot_traces", lambda *_: True)
    monkeypatch.setattr(resources, "get_memory_budget", lambda: 256*1024**2)
    reserve = resources.reserve_dense_workspace
    barrier = Barrier(2)
    state_lock = Lock()
    first_calls = set()
    observed = []

    @contextmanager
    def monitored(requested, limit):
        # Make the first optional workspace requests from the two real native
        # deletion fits overlap; record whether their joint allowance permits it.
        thread = current_thread()
        with state_lock:
            first = thread is not main_thread() and thread not in first_calls
            if first:
                first_calls.add(thread)
        with reserve(requested, limit) as granted:
            if first:
                barrier.wait(timeout=10)
            with state_lock:
                observed.append((requested, granted, thread is main_thread()))
            yield granted

    monkeypatch.setattr(resources, "reserve_dense_workspace", monitored)
    rows, parallel = run(tmp_path, "parallel", [*args, "--dense-ibd-budget-mib", "32",
                                                "--jackknife-workers", "2"])
    assert len(first_calls)==2 and any(granted and not main for _,granted,main in observed)
    assert resources._reserved_dense_bytes == 0
    assert parallel["jackknife_group_sizes"] == qc["jackknife_group_sizes"]
    assert parallel["jackknife_failures"] == qc["jackknife_failures"] == []
    assert set(rows) == set(reference)
    for method in rows:
        for key in ("h2","additive_variance","working_se","jackknife_se","ibd_working_se_mcse"):
            assert float(rows[method][key]) == pytest.approx(float(reference[method][key]), rel=1e-8, abs=1e-10)
        np.testing.assert_allclose(parallel["jackknife_h2"][method], qc["jackknife_h2"][method], rtol=1e-8, atol=1e-10)
        assert parallel["weights"][method] == pytest.approx(qc["weights"][method], rel=1e-8, abs=1e-10)
    name = "he_reml_sibling_one_parent_fixed"
    assert parallel["weights"][name]["sib_duo"] == -.05
    refweights=qc["working_component_diagnostics"]["he_reml_comparisons"]["delete_group_weights"]
    for group, methods in parallel["working_component_diagnostics"]["he_reml_comparisons"]["delete_group_weights"].items():
        for method, weights in methods.items():
            assert weights == pytest.approx(refweights[group][method], rel=1e-8, abs=1e-10)
