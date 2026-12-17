"""End-to-end tests for selecting the IBD fit on measured offspring."""
import csv
import json
import sqlite3

import numpy as np
import pytest

from snipar.rdr_power import cli, policy
from snipar.rdr_reml_grm import build
from snipar.scripts.rdr import main
from test_rdr import check


@pytest.fixture(scope="module")
def roster(tmp_path_factory):
    root = tmp_path_factory.mktemp("composition")
    check(root, nclans=48, complete_pairs=True)
    (root / "hbd").write_text("id\tchrom\tstart_cm\tend_cm\n")
    build(root / "gen", root / "seg", root / "mask", root / "hbd", root / "k.npz")
    # Relatives in this fixture are all related on the first parental side.
    # Reverse parent order in one quarter of the clans, keeping each child's
    # observed parent and copy assignment fixed, to exercise both PP and MM.
    lines = (root / "ped").read_text().splitlines()
    rows = [lines[0]]
    for line in lines[1:]:
        fields = line.split()
        if int(fields[-1][1:]) % 4 == 0:
            fields[2], fields[3] = fields[3], fields[2]
        rows.append("\t".join(fields))
    (root / "ped").write_text("\n".join(rows) + "\n")
    main(
        [
            "design",
            "--pedigree",
            str(root / "ped"),
            "--genotyped",
            str(root / "gen"),
            "--segments",
            str(root / "seg"),
            "--origins",
            str(root / "orig"),
            "--mask",
            str(root / "mask"),
            "--origin-policy",
            "fallback",
            "--origin-resolved",
            "--hbd",
            str(root / "hbd"),
            "--out",
            str(root / "origins.db"),
        ]
    )
    return root


def run(root, tmp, name, mode, extra_count, *options, cache="origins.db", external=True):
    with sqlite3.connect(root / cache) as db:
        roles = dict(db.execute("SELECT id,mode FROM people"))
    rows = (root / "ph").read_text().splitlines()
    first = [x for x in rows[1:] if roles[x.split()[0]] == mode]
    other = "trio" if mode == "duo" else "duo"
    rest = [x for x in rows[1:] if roles[x.split()[0]] == other]
    assert len(first) == (192 if mode == "sib" else 144)
    # Include the same people in the genotype design for all fits.
    ph = tmp / (name + ".ph")
    ph.write_text("\n".join([rows[0], *first, *rest[:extra_count]]) + "\n")
    source = ["--grm", str(root / "k.npz")] if external else []
    cli.main(
        ["--design", str(root / cache), "--phenotypes", str(ph), *source, "--out", str(tmp / name), *options],
        joint12=True,
    )
    with (tmp / (name + ".estimates.tsv")).open() as handle:
        results = {a["method"]: a for a in csv.DictReader(handle, delimiter="\t")}
    return results, json.loads((tmp / (name + ".qc.json")).read_text())


@pytest.mark.parametrize("extra", [0, 16, 17])
def test_only_trio_step_changes(roster, tmp_path, extra):
    result, qc = run(roster, tmp_path, "auto", "trio", extra)
    base, one = run(roster, tmp_path, "one", "trio", extra, "--one-step")
    assert set(qc["weights"]["joint12"]) == set(one["weights"]["joint12"])
    assert {"within", "within_sum", "sibship_fisher", "contrast_reml", "trio_rdr", "rdr_fisher"} <= set(
        qc["weights"]["joint12"]
    )
    if extra:
        assert "duo_trio" in qc["weights"]["joint12"]
    assert qc["composition_policy"]["measured"] == 144 + extra
    if extra == 17:
        assert qc["joint12_estimator"] == "one_step"
        assert result["joint12"] == base["joint12"]
        return
    assert qc["joint12_estimator"] == "trio_converged"
    detail = qc["working_component_diagnostics"]["converged_components"]
    assert list(detail["fits"]) == ["rdr_fisher"]
    assert detail["fits"]["rdr_fisher"]["converged"]
    assert qc["components"]["sibship_fisher"] == pytest.approx(one["components"]["sibship_fisher"])
    assert qc["components"]["rdr_fisher"] == pytest.approx(
        detail["fits"]["rdr_fisher"]["coefficients"]["a"] / qc["reference_variance"]
    )
    assert "sharing_test" in qc
    assert float(result["joint12"]["working_se"]) > 0


def test_trio_failure_reverts_to_one_step(roster, tmp_path, monkeypatch):
    def fail(*args, **kwargs):
        raise ValueError("unidentified test likelihood")

    monkeypatch.setattr(cli.TrioDesign, "fit", fail)
    auto, qc = run(roster, tmp_path, "auto", "trio", 16)
    base, _ = run(roster, tmp_path, "one", "trio", 16, "--one-step")
    assert auto["joint12"] == base["joint12"]
    assert "unidentified" in qc["composition_policy"]["reason"]


def test_origin_selection_and_fallback(roster, tmp_path):
    auto, qc = run(roster, tmp_path, "auto", "duo", 16)
    explicit, _ = run(roster, tmp_path, "explicit", "duo", 16, "--origin-resolved")
    assert qc["composition_policy"]["duo_fraction"] == 0.9
    assert qc["joint12_estimator"] == "origin_resolved"
    for field in ["h2", "working_se"]:
        assert auto["joint12"][field] == explicit["joint12_origin"][field]
        assert auto["joint12_pooled"][field] == explicit["joint12"][field]
    assert qc["weights"]["joint12"] == qc["weights"]["joint12_origin"]
    assert set(qc["weights"]["joint12"]) <= set(qc["component_summary"]["labels"])
    with (tmp_path / "auto.components.tsv").open() as handle:
        parts = list(csv.DictReader(handle, delimiter="\t"))
    scores = np.array([float(row["score"]) for row in parts])
    weights = np.array([float(row["joint12_weight"]) for row in parts])
    response = np.array([float(row["response"]) for row in parts])
    contrast = np.array([float(row["within_weight"]) - float(row["between_weight"]) for row in parts])
    cov = np.asarray(qc["component_summary"]["covariance"])
    assert weights @ response == pytest.approx(1)
    assert weights @ scores == pytest.approx(float(auto["joint12"]["h2"]))
    assert weights @ cov @ weights == pytest.approx(float(auto["joint12"]["working_se"]) ** 2)
    assert contrast @ scores == pytest.approx(qc["sharing_test"]["difference"])
    assert contrast @ cov @ contrast == pytest.approx(qc["sharing_test"]["working_se"] ** 2)
    cached, details = run(roster, tmp_path, "cached", "duo", 16, external=False)
    assert details["composition_policy"]["sibling_source"] == "design"
    for key in ["h2", "working_se"]:
        assert float(cached["joint12"][key]) == pytest.approx(float(auto["joint12"][key]), abs=1e-9)
    _, old = run(roster, tmp_path, "old", "duo", 16, cache="out")
    assert old["joint12_estimator"] == "one_step"
    assert "no origin columns" in old["composition_policy"]["reason"]
    _, below = run(roster, tmp_path, "below", "duo", 17)
    assert below["joint12_estimator"] == "one_step"


def test_mixed_origin_support_is_measured_only():
    edges = dict(
        i=np.array([0, 0, 1]),
        j=np.array([1, 2, 2]),
        chan=np.array([4, 4, 4]),
        q_origin=np.array([[0, 1, 0, 0, 0], [0, 0, 1, 0, 0], [1, 0, 0, 0, 0]]),
    )
    assert not policy.informative(edges, np.array([True, True, False]))
    assert policy.informative(edges, np.ones(3, dtype=bool))
    edges["q_origin"][2, :] = [0, 0, 0, 0, 1]
    assert not policy.informative(edges, np.ones(3, dtype=bool))
    edges["chan"][:] = 5
    assert policy.informative(edges, np.ones(3, dtype=bool))


def test_memory_guard_does_not_force_explicit_pairs(roster, tmp_path, monkeypatch):
    def limited(*unused):
        raise MemoryError("under pressure")

    monkeypatch.setattr(policy, "informative", limited)
    auto, qc = run(roster, tmp_path, "auto", "duo", 16)
    one, _ = run(roster, tmp_path, "one", "duo", 16, "--one-step")
    assert qc["joint12_estimator"] == "one_step"
    assert auto["joint12"] == one["joint12"]
    assert "memory" in qc["composition_policy"]["reason"]


def test_singleton_trios_keep_the_reduced_combination(roster, tmp_path):
    # One typed child from each of two complete families per clan.
    typed = (roster / "gen").read_text().splitlines()
    kept = [row for row in typed[1:] if row.endswith(("f20", "f40", "f2m", "f2p", "f4m", "f4p"))]
    assert len(kept) == 48 * 6
    (tmp_path / "typed").write_text("\n".join([typed[0], *kept]) + "\n")
    pedigree = (roster / "ped").read_text().splitlines()
    rows = [row for row in pedigree[1:] if row.split()[1] in kept]
    (tmp_path / "ped").write_text("\n".join([pedigree[0], *rows]) + "\n")
    main(
        [
            "design",
            "--pedigree",
            str(tmp_path / "ped"),
            "--genotyped",
            str(tmp_path / "typed"),
            "--segments",
            str(roster / "seg"),
            "--mask",
            str(roster / "mask"),
            "--out",
            str(tmp_path / "db"),
        ]
    )
    cli.main(
        [
            "--design",
            str(tmp_path / "db"),
            "--phenotypes",
            str(roster / "ph"),
            "--out",
            str(tmp_path / "solo"),
        ],
        joint12=True,
    )
    qc = json.loads((tmp_path / "solo.qc.json").read_text())
    assert qc["joint12_estimator"] == "trio_converged"
    assert qc["weights"]["joint12"] == pytest.approx({"rdr_fisher": 1})
    assert set(qc["weights"]["joint12_four"]) == {"trio_rdr", "rdr_fisher"}


@pytest.mark.parametrize(
    "external,options",
    [
        (False, ()),
        (True, ("--contrast-solver", "exact")),
        (True, ("--materialize-scores",)),
    ],
)
def test_sibling_only_primary_and_sharing(roster, tmp_path, external, options):
    # The cache includes trios and duos. Only sibling families are measured.
    fit, qc = run(roster, tmp_path, "auto", "sib", 0, *options, external=external)
    previous, old = run(roster, tmp_path, "old", "sib", 0, "--one-step", *options, external=external)
    primary = {"within_sum", "contrast_reml"}
    within = {"within", "within_sum", "sibship_fisher"}
    bank = within | {"contrast_reml", "sib_sib"}
    assert qc["composition_policy"]["selected"] == qc["joint12_estimator"] == "sibling_only"
    assert qc["joint12_component_count"] == 2
    assert set(qc["weights"]["joint12"]) == primary
    assert set(old["weights"]["joint12"]) == bank
    assert qc["h_pilot"] == old["h_pilot"]
    assert qc["sharing_test"] == old["sharing_test"]
    assert qc["sharing_test"]["available"]
    assert set(qc["sharing_test"]["weights"]["within"]) == within
    assert set(qc["sharing_test"]["weights"]["between"]) == {"sib_sib"}
    assert not qc["working_information"]["available"]
    assert fit["sibling"] == previous["sibling"]

    # Recalculate both the primary estimate and the diagnostic from the
    # exported scores, including uncertainty in the phenotype denominator.
    with (tmp_path / "auto.components.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    with (tmp_path / "auto.component_covariance.tsv").open() as f:
        cov = list(csv.DictReader(f, delimiter="\t"))
    names = [row["component"] for row in rows]
    assert set(names) == bank
    assert [row["component"] for row in cov] == names
    V = np.array([[float(row[k]) for k in names] for row in cov])
    h = np.array([float(row["h2"]) for row in rows])
    weights = np.array([float(row["joint12_weight"]) for row in rows])
    diff = np.array([float(row["within_weight"]) - float(row["between_weight"]) for row in rows])
    assert all(weights[j] == 0 for j, k in enumerate(names) if k not in primary)
    assert diff[names.index("contrast_reml")] == 0
    np.testing.assert_allclose(
        [weights @ h, weights @ V @ weights],
        [float(fit["joint12"]["h2"]), float(fit["joint12"]["working_se"]) ** 2],
    )
    np.testing.assert_allclose(
        [diff @ h, diff @ V @ diff], [qc["sharing_test"]["difference"], qc["sharing_test"]["working_se"] ** 2]
    )

    # Solve independently for the two weights using the previous full-bank Gram.
    summary = old["component_summary"]
    g = np.asarray(summary["standardized_trace_gram"])
    ix = [summary["labels"].index(k) for k in ("within_sum", "contrast_reml")]
    A = np.eye(len(g))[ix]
    A[:, -1] = -old["h_pilot"]
    W = A @ g @ A.T
    expected = np.linalg.solve(W, np.ones(2))
    np.testing.assert_allclose(
        weights[[names.index(k) for k in ("within_sum", "contrast_reml")]], expected / expected.sum()
    )


def test_sibling_selection_and_deletions(roster, tmp_path):
    active, full = run(
        roster,
        tmp_path,
        "active",
        "sib",
        0,
        "--jackknife-groups",
        "3",
        "--jackknife-workers",
        "1",
        "--save-jackknife-components",
        external=False,
    )
    assert len(full["jackknife_component_fits"]) == 3
    for deletion in full["jackknife_component_fits"]:
        assert set(deletion["weights"]["joint12"]) == {"within_sum", "contrast_reml"}
    off, qc = run(roster, tmp_path, "off", "sib", 0, "--no-sibling-differences", external=False)
    for field in ("h2", "working_se"):
        assert active["joint12"][field] == off["joint12"][field]
    assert qc["sharing_test"]["available"]
    assert full["weights"]["joint12"] == qc["weights"]["joint12"]
    _, mixed = run(roster, tmp_path, "mixed", "sib", 1, external=False)
    assert mixed["joint12_estimator"] == "one_step"
    assert "within" in mixed["weights"]["joint12"]


def test_sibling_only_fallback_preserves_pool(roster, tmp_path, monkeypatch, capsys):
    from snipar.rdr_power import contrast

    monkeypatch.setattr(contrast, "fit_contrast", lambda *a, **kw: None)
    result, qc = run(roster, tmp_path, "fallback", "sib", 0, "--materialize-scores")
    assert qc["composition_policy"]["selected"] == "standard"
    assert qc["joint12_estimator"] == "one_step"
    assert "contrast_reml" in qc["composition_policy"]["reason"]
    assert "Sibling-only fit unavailable" in capsys.readouterr().err
    base, old = run(roster, tmp_path, "ref", "sib", 0, "--one-step", "--materialize-scores")
    assert result["joint12"] == base["joint12"]
    assert qc["sharing_test"] == old["sharing_test"]
