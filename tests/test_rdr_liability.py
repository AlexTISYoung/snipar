"""Binary conversions in the observed-transmission analyses."""
import csv
import json

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import ndtri
from scipy.stats import norm

from snipar import rdr_liability as liability
from snipar import rdr_snp_fit
from snipar.rdr_power.binary import FamilyEntries
from snipar.scripts.rdr import main
from test_rdr_snp_pipeline import rows, simulate_panel
from test_rdr_snp_fit import cohort
from test_rdr_pooled_stream import design_at


def threshold_joint(p, q, r):
    """Direct one-dimensional integration, independent of the derivative code."""
    return quad(
        lambda z: norm.pdf(z) * norm.cdf((r * z + ndtri(q)) / np.sqrt(1 - r * r)),
        -ndtri(p),
        np.inf,
        epsabs=1e-12,
    )[0]


@pytest.mark.parametrize("k,p", [(0.05, 0.4), (0.2, 0.2), (0.7, 0.38)])
def test_selection_table_and_liability_identity(k, p):
    n = 100
    y = (np.arange(n) < round(n * p)).astype(int)
    x = np.zeros((n, 0))
    trait = liability.outcome(y, x, "trait", k)
    terms = liability.risk_terms(trait)
    pairs = np.array([[0], [1]])
    pair = liability.PairResponse(*terms, pairs)
    b = (p * (1 - p) * norm.pdf(ndtri(k)) ** 2) / (k * (1 - k)) ** 2
    np.testing.assert_allclose(pair.evaluate(0), [0, b], atol=1e-12)

    def sampled(r):
        both = threshold_joint(k, k, r)
        prob = np.array([[1 - 2 * k + both, k - both], [k - both, both]])
        sample = np.array([(1 - p) / (1 - k), p / k])
        observed = prob * np.outer(sample, sample)
        y = np.array([-p, 1 - p]) / np.sqrt(p * (1 - p))
        return y @ observed @ y / observed.sum()

    for r in [-0.12, 0.2, 0.6]:
        value, derivative = pair.evaluate(r)
        np.testing.assert_allclose(value, sampled(r), atol=1e-10)
        np.testing.assert_allclose(
            derivative, (sampled(r + 1.0e-5) - sampled(r - 1.0e-5)) / 2.0e-5, rtol=1e-6
        )
        out = liability.profile(trait, pairs, value)
        np.testing.assert_allclose(out["sibling_liability_correlation"], r, atol=1e-9)
        assert out["prevalence_source"] == "supplied"


def test_different_risks_pearson_and_centered():
    y = np.asarray([0, 1, 1, 0])
    p = np.array([0.02, 0.15, 0.35, 0.41])
    for scale in ["mean_sd_adjusted", "mean_adjusted"]:
        z = y - p
        if scale == "mean_sd_adjusted":
            z /= np.sqrt(p * (1 - p))
        info = {"binary_traits": ["case"], "scale": scale}
        out = liability.outcome(z, np.empty((4, 0)), "case", info=info)
        np.testing.assert_array_equal(out.status, y)
        np.testing.assert_allclose(out.probabilities, p)
        assert liability.outcome(z, np.empty((4, 0)), "generic") is None
        pairs = np.array([[0, 2], [1, 3]])
        response = liability.PairResponse(*liability.risk_terms(out), pairs)
        v = np.sqrt(p * (1 - p)) if out.standardized else np.full(len(y), np.sqrt(np.mean(p * (1 - p))))
        expected = np.mean(
            [(threshold_joint(p[i], p[j], 0.33) - p[i] * p[j]) / (v[i] * v[j]) for i, j in pairs.T]
        )
        np.testing.assert_allclose(response.evaluate(0.33)[0], expected, atol=1e-10)


@pytest.mark.parametrize(
    "data",
    [
        "K\tvalue\nd\t0.1",
        "trait\tprevalence\n",
        "trait\tprevalence\nd\t0",
        "trait\tprevalence\nd\t.1\nd\t.2",
        "trait\tprevalence\nd\tnan",
        "trait\tprevalence\nd\t1",
        "trait\tprevalence\nd\t15",
    ],
)
def test_prevalences_must_be_unique_probabilities(tmp_path, data):
    f = tmp_path / "risks"
    f.write_text(data)
    with pytest.raises(ValueError):
        liability.read_prevalences(f)
    with pytest.raises(ValueError, match="not a 0/1"):
        liability.outcome(np.arange(9), np.empty((9, 0)), "cont", 0.4)


def test_empirical_variance_direct_dense():
    rng = np.random.default_rng(452)
    g = np.repeat([2, 0, 3, 1], [2, 1, 4, 3])
    n = len(g)
    i, j = liability.full_sibling_pairs(g)
    blocks = FamilyEntries(n, (i, j))
    A = rng.normal(size=(n, n))
    A = (A + A.T) / 2
    r = 0.18
    C = (1 - r) * np.eye(n) + r * (g[:, None] == g[None, :])
    y = rng.normal(size=n)
    gauss = 2 * np.trace(A @ C @ A @ C)
    actual = blocks.empirical_variance(blocks.take(A), g, y, r, gauss)
    expected = gauss
    for a in range(4):
        idx = np.nonzero(g == a)[0]
        B = A[np.ix_(idx, idx)]
        W = C[np.ix_(idx, idx)]
        value = y[idx] @ B @ y[idx] - np.trace(B @ W)
        expected += value**2 - 2 * np.trace(B @ W @ B @ W)
    np.testing.assert_allclose(actual, expected)


def write_binary(folder):
    ph = rows(folder / "ph")
    with (folder / "indicators").open("w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["id", "case", "q", "age", "pc1", "case2"])
        for i, r in enumerate(ph):
            y = float(r["y"])
            w.writerow([r["id"], int(y > 0.12), y, r["age"], np.sin(i), int(y < -0.6)])
    (folder / "risk.tsv").write_text("trait\tprevalence\ncase\t0.15\ncase2\t0.12\n")


def test_direct_automatic_conversion_is_identical_in_all_ibd_backends(tmp_path):
    a = design_at(tmp_path)
    write_binary(tmp_path)

    def run(label, *flags):
        main(
            [
                "joint12",
                "--design",
                str(a.out),
                "--phenotypes",
                str(tmp_path / "indicators"),
                "--trait",
                "case",
                "--covariates",
                "age",
                "--jackknife-groups",
                "0",
                "--interval-se",
                "working",
                "--out",
                str(tmp_path / label),
                *flags,
            ]
        )
        return {r["method"]: r for r in rows(tmp_path / (label + ".estimates.tsv"))}

    supplied = ["--population-prevalence", ".15"]
    a0 = run("observed", "--no-liability")
    a1 = run("auto")
    a2 = run("listed", "--population-prevalences", str(tmp_path / "risk.tsv"))
    exact = run("exact", *supplied, "--contrast-solver", "exact")
    dense = run("full", *supplied, "--materialize-scores", "--grm", str(tmp_path / "king.npz"))
    slq = run("slq", *supplied, "--contrast-solver", "lanczos", "--contrast-probes", "96")
    assert "liability_h2" not in a0["joint12"]
    assert float(a2["joint12"]["population_prevalence"]) == 0.15
    assert a1["joint12"]["prevalence_source"] == "sample"
    assert a1["joint12"]["liability_h2"] != a2["joint12"]["liability_h2"]
    for m in a2:
        assert a0[m]["h2"] == a1[m]["h2"] == a2[m]["h2"]
        for field in ["liability_h2", "liability_se", "sibling_response", "empirical_sibship_se"]:
            np.testing.assert_allclose(float(exact[m][field]), float(a2[m][field]), rtol=2e-8, atol=1e-9)
            np.testing.assert_allclose(float(exact[m][field]), float(dense[m][field]), rtol=2e-8, atol=1e-9)
            np.testing.assert_allclose(float(exact[m][field]), float(slq[m][field]), rtol=0.08, atol=0.008)
    meta = json.loads((tmp_path / "listed.qc.json").read_text())["liability"]
    row = a2["joint12"]
    d0, d1 = liability.derivatives(meta)
    response = d0 + (d1 - d0) * float(row["sibling_response"])
    np.testing.assert_allclose(float(row["liability_h2"]) * response, float(row["h2"]))
    np.testing.assert_allclose(float(row["liability_se"]) * response, float(row["empirical_sibship_se"]))


def test_binary_two_bins_total_covariance_and_tiling(tmp_path):
    y, x, f, perm, k, q, excluded = cohort()
    y = (y > 0.1).astype(float)
    n = len(y)
    bins = [(str(i), k[i][np.ix_(perm, perm)], q[i][np.ix_(perm, perm)]) for i in range(2)]
    inv = np.argsort(perm)
    binary = liability.outcome(y, x, "case")
    params = liability.profile(binary, liability.full_sibling_pairs(f), 0.15)

    def fit(**extra):
        return rdr_snp_fit.estimate(
            y,
            x,
            f,
            bins,
            inv,
            excluded,
            tmp_path,
            ("0",),
            (k[-1], q[-1]),
            fitted_se=(["1"], 256, 17),
            fitted_total=True,
            also_snp_only=True,
            liability=params,
            **extra,
        )

    h, qc = fit()
    ht, qt = fit(tile_bytes=65536)
    for name in ["sibling_response", "inverse_response"]:
        np.testing.assert_allclose(qc["liability"][name], qt["liability"][name], rtol=1e-8, atol=1e-9)
    for name in ["covariance", "liability_covariance"]:
        np.testing.assert_allclose(
            qc["fitted_component_se"][name], qt["fitted_component_se"][name], atol=1e-8
        )
    s = qc["fitted_component_se"]
    r = {r["parameter"]: r for r in s["rows"]}
    for key in ["h2", "liability_h2"]:
        np.testing.assert_allclose(
            r["rare_snp"][key] + r["common_snp"][key] + r["residual_ibd"][key], r["total"][key]
        )
    co = s["parameters"]
    mat = np.asarray(s["liability_covariance"])
    i = [co.index(v) for v in ("rare_snp", "common_snp", "residual_ibd")]
    np.testing.assert_allclose(mat[i].sum(0), mat[co.index("total")], atol=1.0e-9)
    np.testing.assert_allclose(np.diag(mat), [r[k]["liability_se"] ** 2 for k in co])
    observed = np.array([h[k] for k in ("residual_ibd", "snp:0", "snp:1")])
    supplied = np.array([r[k]["liability_h2"] for k in ("residual_ibd", "common_snp", "rare_snp")])
    b, w = liability.derivatives(params)
    J = b * np.eye(3) + (w - b) * np.asarray(qc["liability"]["sibling_response"])
    np.testing.assert_allclose(J @ supplied, observed, atol=1e-9)
    obs_index = [co.index(v) for v in ("residual_ibd", "common_snp", "rare_snp")]
    ix = np.ix_(obs_index, obs_index)
    np.testing.assert_allclose(J @ mat[ix] @ J.T, np.asarray(s["covariance"])[ix], atol=1.0e-9)


def test_marker_cli_joint_and_between_only(tmp_path):
    from test_rdr import check

    check(tmp_path)
    write_binary(tmp_path)
    simulate_panel(tmp_path)
    from snipar.rdr_reml_grm import build

    (tmp_path / "hbd").write_text("id\tchrom\tstart_cm\tend_cm\n")
    build(tmp_path / "gen", tmp_path / "seg", tmp_path / "mask", tmp_path / "hbd", tmp_path / "ibd.npz")
    main(
        [
            "snp-grm",
            "--vcf",
            str(tmp_path / "chip.vcf"),
            "--pedigree",
            str(tmp_path / "ped"),
            "--origins",
            str(tmp_path / "orig.bp"),
            "--out",
            str(tmp_path / "array"),
        ]
    )
    args = [
        "snp-fit",
        "--matrices",
        str(tmp_path / "array"),
        "--phenotypes",
        str(tmp_path / "indicators"),
        "--trait",
        "case",
        "--covariates",
        "age",
        "--fitted-component-se",
        "--common-bins",
        "common",
        "--between-only",
        "--jackknife-groups",
        "0",
        "--population-prevalence",
        "0.21",
    ]
    main([*args, "--out", str(tmp_path / "m")])
    main(
        [
            *args,
            "--design",
            str(tmp_path / "out"),
            "--grm",
            str(tmp_path / "ibd.npz"),
            "--also-snp-only",
            "--fitted-total",
            "--out",
            str(tmp_path / "j"),
        ]
    )
    main(
        [
            "snp-rhe",
            "--vcf",
            str(tmp_path / "chip.vcf"),
            "--pedigree",
            str(tmp_path / "ped"),
            "--origins",
            str(tmp_path / "orig.bp"),
            "--trait",
            "case",
            "--covariates",
            "age",
            "--phenotypes",
            str(tmp_path / "indicators"),
            "--fitted-component-se",
            "--between-only",
            "--common-bins",
            "common",
            "--population-prevalence",
            "0.21",
            "--probes",
            "256",
            "--component-se-probes",
            "256",
            "--out",
            str(tmp_path / "rhe"),
        ]
    )
    exact = rows(tmp_path / "m.fitted_components.tsv")
    sketched = rows(tmp_path / "rhe/fitted_components.tsv")
    main([
        "snp-rhe", "--matrices", str(tmp_path / "array"), "--between-only",
        "--phenotypes", str(tmp_path / "indicators"), "--pheno", "case", "--covariates", "age",
        "--common-bins", "common", "--population-prevalence", "0.21",
        "--probes", "256", "--component-se-probes", "256", "--out", str(tmp_path / "stored"),
    ])
    cached = rows(tmp_path / "stored/fitted_components.tsv")
    for r, a in zip(cached, sketched, strict=True):
        for field in ("h2", "fitted_se", "liability_h2", "liability_se"):
            np.testing.assert_allclose(float(r[field]), float(a[field]), atol=5e-7, rtol=1e-6)
    for r, a in zip(exact, sketched, strict=True):
        for field in ("h2", "fitted_se", "liability_h2", "liability_se"):
            np.testing.assert_allclose(float(r[field]), float(a[field]), atol=5.0e-7, rtol=1.0e-6)
    for table in ("liability", "fitted_liability", "liability_numerical"):
        assert (tmp_path / "rhe" / (table + "_covariance.tsv")).is_file()
    for label in ["m", "j"]:
        native = {r["parameter"]: r for r in rows(tmp_path / (label + ".estimates.tsv"))}
        fitted = {r["parameter"]: r for r in rows(tmp_path / (label + ".fitted_components.tsv"))}
        for name in fitted:
            row = fitted[name]
            assert row["prevalence_source"] == "supplied"
            assert float(row["population_prevalence"]) == 0.21
            assert float(row["liability_se"]) >= 0
            np.testing.assert_allclose(
                float(row["liability_h2"]), float(native[name]["liability_h2"]), atol=1.0e-8
            )
        assert (tmp_path / (label + ".fitted_liability_covariance.tsv")).is_file()


def test_partial_prevalence_panel_uses_each_pair_roster(tmp_path):
    from test_rdr import check

    check(tmp_path)
    write_binary(tmp_path)
    simulate_panel(tmp_path)
    main(
        [
            "snp-grm",
            "--vcf",
            str(tmp_path / "chip.vcf"),
            "--pedigree",
            str(tmp_path / "ped"),
            "--origins",
            str(tmp_path / "orig.bp"),
            "--out",
            str(tmp_path / "array"),
        ]
    )
    (tmp_path / "risks").write_text("trait\tprevalence\ncase2\t0.12\n")
    data = rows(tmp_path / "indicators")
    with (tmp_path / "panel").open("w") as handle:
        w = csv.DictWriter(handle, fieldnames=list(data[0]), delimiter="\t")
        w.writeheader()
        for i, r in enumerate(data):
            if i % 5 == 0:
                r["case2"] = "NA"
            w.writerow(r)
    args = [
        "snp-rg",
        "--matrices",
        str(tmp_path / "array"),
        "--phenotypes",
        str(tmp_path / "panel"),
        "--traits",
        "q",
        "pc1",
        "case",
        "case2",
        "--trace-probes",
        "0",
    ]

    def run(name, *flags):
        main([*args, *flags, "--out", str(tmp_path / name)])
        return {(r["trait1"], r["trait2"]): r for r in rows(tmp_path / name / "correlations.tsv")}

    flags = ["--population-prevalences", str(tmp_path / "risks")]
    observed = run("observed", "--between-only", "--no-liability")
    between = run("between", "--between-only", *flags)
    local = run("local", *flags)
    assert set(between) == set(observed) == set(local) and len(local) == 6
    for pair, r in between.items():
        for k in ("h2_1", "h2_2", "c12", "rg", "se_rg", "cases1", "cases2"):
            assert r[k] == observed[pair][k]
        if pair == ("q", "pc1"):
            assert not r["liability_method"]
            continue
        assert r["liability_method"] == "between_family"
        if r["rg"]:
            np.testing.assert_allclose(float(r["rg"]), float(r["liability_rg"]))
            np.testing.assert_allclose(float(r["se_rg"]), float(r["liability_se_rg"]))
        if "case2" in pair:
            assert float(r["population_prevalence2"]) == 0.12
            assert r["prevalence_source2"] == "supplied"
        if "case" in pair:
            t = str(pair.index("case") + 1)
            assert r["prevalence_source" + t] == "sample"
            p = int(r["cases" + t]) / int(r["n"])
            np.testing.assert_allclose(float(r["population_prevalence" + t]), p)
            factor = p * (1 - p) / norm.pdf(ndtri(p)) ** 2
            np.testing.assert_allclose(float(r["liability_h2_" + t]), factor * float(r["h2_" + t]))
    assert int(between["case", "case2"]["n"]) < int(between["q", "case"]["n"])
    assert local["case", "case2"]["liability_method"] == "local"
    assert not any(k.startswith("liability_") for k in observed["q", "case"])


def test_risk_failure_preserves_observed_data_and_case_counts(tmp_path):
    from types import SimpleNamespace

    args = SimpleNamespace(phenotypes=tmp_path / "raw.tsv", trait="affected")
    y = np.r_[np.ones(5), np.zeros(15)]
    model, counts = liability.single(args, y, y[:, None])
    assert model is None and "warning" in counts
    assert (counts["cases"], counts["controls"]) == (5, 15)
    args.no_liability = True
    model, counts = liability.single(args, y, y[:, None])
    assert model is None and counts == {"cases": 5, "controls": 15}


def test_population_offset_with_different_risks():
    # Compare against direct enumeration of the four selected cells.
    pi = np.array([0.1, 0.42, 0.12, 0.76, 0.60])
    p, f = 0.13, 0.4
    risks = pi / (pi + (1 - pi) * (f / (1 - f)) / (p / (1 - p)))
    y = np.arange(5) < 2
    pairs = np.array([[0, 1, 2], [1, 3, 4]])
    for scaled in (False, True):
        t = liability.Outcome(y, pi, scaled, p, "model")
        obj = liability.PairResponse(*liability.risk_terms(t), pairs)
        sd = np.sqrt(pi * (1 - pi)) if scaled else np.full(len(pi), np.sqrt(np.mean(pi * (1 - pi))))

        def direct(r):
            expectation = []
            for i, j in pairs.T:
                u, v = risks[i], risks[j]
                joint = threshold_joint(u, v, r)
                tab = np.array([[1 - u - v + joint, v - joint], [u - joint, joint]])
                sampling = np.array([(1 - f) / (1 - p), f / p])
                sel = tab * np.outer(sampling, sampling)
                z = np.array([0.0, 1.0])
                expectation.append((z - pi[i]) @ sel @ (z - pi[j]) / (sd[i] * sd[j] * sel.sum()))
            return np.mean(expectation)

        r, h = 0.36, 1e-5
        np.testing.assert_allclose(
            obj.evaluate(r), (direct(r), (direct(r + h) - direct(r - h)) / (2 * h)), rtol=1.0e-8
        )


def test_optional_matched_liability_summary(tmp_path):
    from test_rdr_report import setup_case

    args = setup_case(tmp_path) + [
        "--scope",
        "genome",
        "--ibd",
        str(tmp_path / "h"),
        "--markers",
        str(tmp_path / "k"),
        "--include-liability",
    ]
    with pytest.raises(SystemExit):
        main(args)
    info = dict(
        model="binary_indicator",
        prevalence_source="supplied",
        cases=3,
        controls=7,
        sample_fraction=0.3,
        population_prevalence=0.12,
        between_derivative=0.5,
    )

    def update(filename, **kw):
        file = tmp_path / filename
        table = rows(file)
        for row in table:
            row.update(kw)
        with file.open("w") as f:
            w = csv.DictWriter(f, fieldnames=list(table[0]), delimiter="\t")
            w.writeheader()
            w.writerows(table)

    file = tmp_path / "h.qc.json"
    file.write_text(json.dumps(dict(json.loads(file.read_text()), liability=info)))
    update(
        "h.estimates.tsv",
        liability_h2=-0.12,
        liability_se=0.48,
        liability_se_method="empirical_sibship",
        empirical_sibship_se=0.24,
        liability_response=0.5,
        population_prevalence=0.12,
    )
    k = tmp_path / "k.qc.json"
    data = json.loads(k.read_text())
    fit = data["fits"][0]
    fit["liability"] = dict(info, population_prevalence=0.13)
    fc = fit["fitted_component_se"]
    fc["liability_covariance"] = (4 * np.asarray(fc["covariance"])).tolist()
    for row in fc["rows"]:
        row.update(liability_h2=2 * row["h2"], liability_se=2 * row["fitted_se"])
    with (tmp_path / "k.fitted_components.tsv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(fc["rows"][0]), delimiter="\t")
        w.writeheader()
        w.writerows(fc["rows"])
    with (tmp_path / "k.fitted_liability_covariance.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["parameter", *fc["parameters"]])
        for k0, v in zip(fc["parameters"], fc["liability_covariance"]):
            w.writerow([k0, *v])
    k.write_text(json.dumps(data))
    with pytest.raises(SystemExit):
        main(args)
    fit["liability"] = info
    k.write_text(json.dumps(data))
    main(args)
    out = (tmp_path / "private/out.json").read_text()
    b = json.loads(out)["liability"]
    assert b["population_prevalence"] == 0.12
    assert b["joint12"] == {"h2": -0.12, "se": 0.48, "method": "empirical_sibship"}
    assert b["markers"]["estimates"]["total"]["h2"] == -0.2
    assert not any(k in out for k in ("local_", "sample_fraction", "cases", "controls"))


def test_pair_report_preserves_units_and_rejects_scale_mismatch(tmp_path):
    from test_rdr_rg_report import request
    from snipar import rdr_rg_meta as meta

    args = request(tmp_path)
    with pytest.raises(SystemExit):
        main(args + ["--liability"])
    fn = tmp_path / "fit_S1/correlations.tsv"
    r = rows(fn)[0]
    r.update(cases1=150, controls1=850, liability_method="between_family")
    factors = [4, 2, 1, 4, 2, 1, 8, 4, 2]
    for k, f in zip(meta.FIELDS[3:], factors, strict=True):
        r["liability_" + k] = float(r[k]) * f
    with fn.open("w") as h:
        w = csv.DictWriter(h, fieldnames=list(r), delimiter="\t")
        w.writeheader()
        w.writerow(r)
    main(args + ["--liability"])
    summary = rows(tmp_path / "S1/correlations.tsv")[0]
    assert list(summary) == list(meta.FIELDS)
    assert float(summary["h2_1"]) == -0.08
    assert float(summary["cov_h1_c"]) == 0.008
    qc = (tmp_path / "S1/qc.json").read_text()
    assert json.loads(qc)["liability_traits"] == ["EA"]
    assert "sensitive" not in qc and "cases" not in qc
    main(request(tmp_path, "S2"))
    sites = tmp_path / "sites.tsv"
    sites.write_text("cohort\tresults\nS1\tS1\nS2\tS2\n")
    with pytest.raises(ValueError, match="liability scales"):
        meta.read_sites(sites)


@pytest.mark.parametrize("joint,between", [(False, True), (False, False), (True, True), (True, False)])
def test_randomized_conversion_full_basis_matches_stored(joint, between, tmp_path):
    from snipar.rdr_snp_rhe import RandomizedFit
    from test_rdr_snp_rhe import example

    y, x, f, features, ibd = example()
    y = (y > 0.1).astype(float)
    ibd = ibd if joint else None
    exc = [(1, 2), (3, 4)]
    params = liability.profile(liability.outcome(y, x, "a", 0.15), liability.full_sibling_pairs(f), 0.08)
    fit = RandomizedFit(
        y,
        x,
        f,
        list(features),
        ibd=ibd,
        between_only=between,
        excluded=exc,
        _orthogonal_check=True,
        fitted_se=(256, 12),
    )
    bins = []

    def replay(consume):
        for key, (g, z) in features.items():
            consume(key, g, z, None)

    for key, (g, z) in features.items():
        fit.add(key, g, z)
        bins.append((key, g.T @ g / len(g), z.T @ z / len(z)))
    h, qc = fit.finish(
        common=["common"], rare=["rare"], also_snp_only=joint, replay=replay, liability=params
    )
    ref, rqc = rdr_snp_fit.estimate(
        y,
        x,
        f,
        bins,
        np.arange(len(f)),
        exc,
        tmp_path,
        ["common"],
        ibd,
        between_only=between,
        also_snp_only=joint,
        liability=params,
        fitted_se=(["rare"], 256, 12),
        fitted_total=joint,
        covariance_fit="phenotype",
    )
    for k in ref:
        np.testing.assert_allclose(h[k], ref[k], atol=1e-7)
    for k in ("sibling_response", "inverse_response"):
        np.testing.assert_allclose(qc["liability"][k], rqc["liability"][k], atol=1e-7)
    for k in ("liability_covariance", "covariance"):
        np.testing.assert_allclose(
            qc["fitted_component_se"][k], rqc["fitted_component_se"][k], rtol=1e-7, atol=1e-8
        )
    assert np.max(np.abs(qc["liability_numerical_covariance"])) == 0
    assert all(row["liability_numerical_se"] == 0 for row in qc["working_rows"])


def test_randomized_probe_batches_include_changes_in_liability_response():
    from snipar.rdr_snp_rhe import RandomizedFit
    from test_rdr_snp_rhe import example

    y, x, f, features, ibd = example()
    y = (y > 0.2).astype(float)
    params = liability.profile(liability.outcome(y, x, "a", 0.12), liability.full_sibling_pairs(f), 0.1)

    def fit(convert):
        obj = RandomizedFit(y, x, f, list(features), probes=192)
        for key, (g, z) in features.items():
            obj.add(key, g, z)
        return obj.finish(common=["common"], rare=["rare"], liability=convert)

    h, qc = fit(params)
    ref, q = fit(None)
    assert h == ref
    np.testing.assert_allclose(qc["numerical_covariance"], q["numerical_covariance"])
    var = np.diag(qc["liability_numerical_covariance"])
    assert np.all(var > 0)
    np.testing.assert_allclose(var, [r["liability_numerical_se"] ** 2 for r in qc["working_rows"]])
