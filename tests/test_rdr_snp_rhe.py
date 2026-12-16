"""Full basis identities and Monte Carlo diagnostics for family RHE."""
import numpy as np
import pytest
from scipy import sparse
from snipar.rdr_snp_rhe import RandomizedFit
from snipar.rdr_snp_stream import estimate


def example(seed=82, nmarkers=110):
    rng = np.random.default_rng(seed)
    family = np.repeat(np.arange(48), np.tile([1, 2, 3, 2, 4, 2], 8))
    rng.shuffle(family)
    n = len(family)
    y = rng.standard_normal(n)
    x = rng.standard_normal((n, 3))
    features = {}
    for name in ("common", "rare"):
        z = rng.standard_normal((nmarkers, n))
        g = z + rng.standard_normal((nmarkers, 48))[:, family]
        for j in range(0, 48, 3):
            z[:, family == j] -= z[:, family == j].mean(1)[:, None]
        features[name] = g, z
    k = rng.standard_normal((n, n // 2))
    k = k @ k.T / n
    anchor = k - 0.4 * np.eye(n)
    return y, x, family, features, (sparse.csr_matrix(k), anchor)


def both(
    joint, between, *, one=False, check=True, seed=81721, probes=128, precision="double", singletons=False
):
    y, x, family, features, ibd = example()
    if singletons:
        family = np.arange(len(y))
    if one:
        features.pop("rare")
    excluded = [(1, 2), (3, 4), (4, 3), (-1, 1)]
    ibd = ibd if joint else None
    fit = RandomizedFit(
        y,
        x,
        family,
        list(features),
        ibd=ibd,
        between_only=between,
        excluded=excluded,
        _orthogonal_check=check,
        probes=probes,
        seed=seed,
        precision=precision,
    )
    bins = []
    for key, (g, z) in features.items():
        for j in range(0, len(g), 17):
            fit.add(key, g[j : j + 17], z[j : j + 17])
        bins.append((key, g.T @ g / len(g), z.T @ z / len(z)))
    h, qc = fit.finish(common=["common"], also_snp_only=joint)
    ref = estimate(
        y,
        x,
        family,
        bins,
        np.arange(len(y)),
        excluded,
        ["common"],
        ibd,
        between,
        None,
        None,
        1 << 20,
        also_snp_only=joint,
    )
    return (h, qc), ref


@pytest.mark.parametrize("joint", [False, True])
@pytest.mark.parametrize("between", [False, True])
@pytest.mark.parametrize("one", [False, True])
def test_full_basis(joint, between, one):
    (h, qc), (href, exact) = both(joint, between, one=one)
    for key in ("working_gram", "response", "numerators"):
        np.testing.assert_allclose(qc[key], exact[key], atol=1.0e-9, rtol=1.0e-10)
    assert h == pytest.approx(href, abs=1.0e-10, rel=1.0e-10)
    assert qc["score_names"] == exact["score_names"]
    assert qc["kernel_names"] == exact["kernel_names"]
    assert qc["scales"] == pytest.approx(exact["scales"])
    assert all(row["numerical_se"] == 0.0 for row in qc["working_rows"])


def test_random_only_off_mask():
    (h, qc), (_, exact) = both(True, False, check=False)
    np.testing.assert_allclose(qc["numerators"], exact["numerators"], atol=1.0e-9)
    assert qc["scales"] == pytest.approx(exact["scales"])
    # The anchor applied to IBD is exact, as are all nuisance or sibling rows.
    diff = np.array(qc["response"]) - exact["response"]
    np.testing.assert_allclose(diff[[2, 4, 5, 6]], 0.0, atol=1.0e-9)
    np.testing.assert_allclose(diff[:, 3:], 0.0, atol=1.0e-9)
    assert abs(diff[0, 0]) < 1.0e-9
    assert abs(diff[1, 1]) > 1.0e-8
    assert h == both(True, False, check=False)[0][0]
    assert qc["probe_groups"] == 16
    assert all(row["numerical_se"] > 0 for row in qc["working_rows"])
    assert all(np.isfinite(value) for value in h.values())


def test_singletons():
    (h, qc), (href, _) = both(False, False, singletons=True)
    assert h == pytest.approx(href, abs=1.0e-10, rel=1.0e-10)
    assert qc["sibling_pairs"] == 0


def test_float32():
    (h, _), (href, _) = both(True, False, precision="single")
    assert h == pytest.approx(href, abs=1.0e-5, rel=1.0e-5)


def test_invalid_inputs():
    y, x, family, features, ibd = example()
    with pytest.raises(ValueError, match="probes"):
        RandomizedFit(y, x, family, ["common"], probes=3)
    f = RandomizedFit(y, x, family, ["common"])
    with pytest.raises(ValueError, match="Unknown"):
        f.add("new", *features["common"])
    with pytest.raises(ValueError, match="markers by"):
        f.add("common", np.eye(2), np.eye(2))
    with pytest.raises(ValueError, match="retained"):
        f.finish()
    f.add("common", *features["common"])
    f.finish()
    with pytest.raises(RuntimeError, match="finished"):
        f.finish()


@pytest.mark.parametrize("kind", ["family_ld", "study_ld"])
def test_family_ld_cli_panel_and_replay(tmp_path, kind):
    import gzip
    import json
    from test_rdr import check
    from test_rdr_snp_pipeline import simulate_panel
    from snipar.scripts.rdr import main

    check(tmp_path)
    simulate_panel(tmp_path)
    inputs = ["--vcf", str(tmp_path / "chip.vcf"), "--pedigree", str(tmp_path / "ped"),
              "--origins", str(tmp_path / "orig.bp"), "--" + kind.replace("_", "-"),
              "--ld-radius", "200", "--maf-breaks", ".01"]
    exact = tmp_path / "exact"
    pilot = tmp_path / "pilot"
    main(["snp-grm", *inputs, "--out", str(exact)])
    main(["snp-rhe", *inputs, "--phenotypes", str(tmp_path / "ph"), "--trait", "y",
          "--block-size", "5", "--probes", "128", "--fitted-component-se",
          "--component-se-probes", "32", "--out", str(pilot)])
    def read(path):
        with gzip.open(path / (kind + ".tsv.gz"), "rt") as f:
            return f.read()
    assert read(exact) == read(pilot)
    manifest = json.loads((exact / "manifest.json").read_text())
    if kind == "study_ld":
        assert manifest[kind]["requested_size"] == 20_000
        assert manifest[kind]["sample_size"] == 18
        assert "ld_mac" in read(exact)
    assert len(manifest["bins"]) == 2 and sum(b["markers"] for b in manifest["bins"]) == 48
    qc = json.loads((pilot / "fit.json").read_text())
    assert qc["marker_scans"] == 3
    assert qc["fitted_component_se"]["feature_replay_verified"]


def test_randomized_cli_uses_the_same_marker_panel(tmp_path):
    from test_rdr import check
    from test_rdr_snp_pipeline import simulate_panel, rows
    from snipar.scripts.rdr import main
    from snipar.rdr_reml_grm import build
    import json

    check(tmp_path)
    simulate_panel(tmp_path)
    hbd = tmp_path / "hbd"
    hbd.write_text("id\tchrom\tstart_cm\tend_cm\n")
    build(tmp_path / "gen", tmp_path / "seg", tmp_path / "mask", hbd, tmp_path / "grm.npz")
    shared = [
        "--vcf",
        str(tmp_path / "chip.vcf"),
        "--pedigree",
        str(tmp_path / "ped"),
        "--origins",
        str(tmp_path / "orig.bp"),
    ]
    trait = ["--phenotypes", str(tmp_path / "ph"), "--trait", "y", "--covariates", "age"]
    ibd = ["--design", str(tmp_path / "out"), "--grm", str(tmp_path / "grm.npz")]

    def run(folder, add):
        root = tmp_path / folder
        main(
            [
                "snp-rhe",
                *shared,
                *trait,
                *add,
                "--common-bins",
                "common",
                "--probes",
                "256",
                "--block-size",
                "5",
                "--out",
                str(root),
            ]
        )
        manifest = json.loads((root / "manifest.json").read_text())
        assert manifest["bins"][0]["markers"] == 48
        assert manifest["bins"][0]["supported_duo_family_loci"] > 0
        assert not list(root.rglob("*.npy"))
        return {r["parameter"]: r for r in rows(root / "estimates.tsv")}

    joint = run("joint", ibd + ["--also-snp-only"])
    reduced = run("without_ibd", [])
    fitted = run("with_cov", ibd + ["--also-snp-only", "--fitted-component-se", "--fitted-score-weights"])
    assert float(fitted["total"]["h2"]) == pytest.approx(float(joint["total"]["h2"]))
    qc2 = json.loads((tmp_path / "with_cov" / "fit.json").read_text())
    assert qc2["marker_scans"] == 2
    assert qc2["fitted_component_se"]["feature_replay_verified"]
    assert (tmp_path / "with_cov" / "fitted_covariance.tsv").is_file()
    assert (tmp_path / "with_cov" / "weighted_covariance.tsv").is_file()
    assert float(joint["total"]["numerical_se"]) == 0.0
    assert float(joint["snp_only"]["h2"]) == pytest.approx(float(reduced["snp_sum"]["h2"]))
    qc = json.loads((tmp_path / "joint" / "fit.json").read_text())
    main(["snp-grm", *shared, "--out", str(tmp_path / "exact")])
    main([
        "snp-rhe", "--matrices", str(tmp_path / "exact"), *trait, *ibd,
        "--also-snp-only", "--fitted-score-weights", "--common-bins", "common",
        "--probes", "256", "--out", str(tmp_path / "stored"),
    ])
    stored = json.loads((tmp_path / "stored" / "fit.json").read_text())
    assert stored["marker_scans"] == 0 and stored["matrix_passes"] == 2
    assert stored["fitted_component_se"]["scans"] == 0
    assert not stored["fitted_component_se"]["feature_replay_verified"]
    assert stored["marker_counts"] == {"common": 48}
    assert (tmp_path / "stored" / "weighted_covariance.tsv").is_file()
    assert not list((tmp_path / "stored").rglob("*.npy"))
    for field in ("working_covariance", "numerical_covariance"):
        np.testing.assert_allclose(stored[field], qc2[field], rtol=2e-5, atol=2e-6)
    for a, b in zip(stored["fitted_component_se"]["rows"], qc2["fitted_component_se"]["rows"], strict=True):
        assert a["parameter"] == b["parameter"]
        for field in ("h2", "fitted_se"):
            assert a[field] == pytest.approx(b[field], rel=2e-5, abs=2e-6)
    main(
        [
            "snp-fit",
            "--matrices",
            str(tmp_path / "exact"),
            *trait,
            *ibd,
            "--tile-mib",
            "2",
            "--jackknife-groups",
            "0",
            "--out",
            str(tmp_path / "ref"),
        ]
    )
    raw = json.loads((tmp_path / "ref.qc.json").read_text())
    base = raw["fits"][0]
    for result in (qc, base):
        fitted_rows = {r["parameter"]: r for r in result["fitted_component_se"]["rows"]}
        assert fitted_rows["total"]["fitted_se"] > 0
        assert fitted_rows["residual_ibd"]["fitted_se"] > 0
        assert fitted_rows["total"]["h2"] == pytest.approx(float(joint["total"]["h2"]), abs=2e-5)
    assert qc["ibd_reference"]["label"] == base["native_ibd_grdr"]["label"] == "joint12-native"
    np.testing.assert_allclose(qc["native_ibd_h2"], base["native_ibd_grdr"]["h2"], atol=2.0e-5)
    run("historical", ibd + ["--ibd-anchor", "joint12"])
    old = json.loads((tmp_path / "historical" / "fit.json").read_text())
    assert old["ibd_reference"]["label"] == "joint12" and "fixed_ibd_h2" in old
    main(
        [
            "snp-fit",
            "--matrices",
            str(tmp_path / "exact"),
            *trait,
            *ibd,
            "--ibd-anchor",
            "joint12",
            "--out",
            str(tmp_path / "fixed"),
        ]
    )
    pilot = json.loads((tmp_path / "fixed.qc.json").read_text())["fits"][0]
    np.testing.assert_allclose(old["numerators"], pilot["numerators"], atol=2.0e-4, rtol=1.0e-5)
    np.testing.assert_allclose(qc["numerators"], base["numerators"], atol=2.0e-4, rtol=1.0e-5)
    np.testing.assert_allclose(qc["ibd_reference"]["h2"], base["native_ibd_grdr"]["h2"], atol=2.0e-6)
    assert "total" not in reduced


def test_rare_carrier_correction_and_projected_covariates():
    from snipar.rdr_snp_rhe import _Moments

    rng = np.random.default_rng(732)
    m = np.zeros((120, 900))
    m[rng.integers(120, size=200), rng.integers(900, size=200)] = 4.0
    major = rng.standard_normal(900)
    m += major
    m[42, :4] = 0.0  # mean-imputed
    q = rng.standard_normal((120, 10))
    p = _Moments(q, *np.triu_indices(120))
    p.add(m, major)
    action, exact = p.finish(900)
    np.testing.assert_allclose(action, m @ (m.T @ q) / 900, atol=1.0e-10)
    np.testing.assert_allclose(exact.toarray(), m @ m.T / 900, atol=1.0e-10)


def test_rare_sum_and_sparse_ibd():
    y, x, family, features, _ = example()
    graph = sparse.csr_matrix((family[:, None] == family[None, :]).astype(float))
    n = len(y)
    # A positive block IBD kernel with variable sibling relatedness.
    u = np.linspace(0.4, 0.8, n)
    k = sparse.diags(1 - u**2) + sparse.diags(u) @ graph @ sparse.diags(u)
    a = k - 0.5 * graph
    f = RandomizedFit(y, x, family, list(features), ibd=(k, a), _orthogonal_check=True)
    for key, (g, z) in features.items():
        f.add(key, g, z)
    h, qc = f.finish(["common"], True, rare=["rare"])
    assert h["snp_sum"] == pytest.approx(h["rare_snp"] + h["common_snp"])
    assert h["snp_only"] == pytest.approx(h["snp_only_rare"] + h["snp_only_common"])
    assert np.isfinite(qc["working_covariance"]).all()


@pytest.mark.parametrize("probes", [16, 31, 34, 127])
def test_numerical_error_with_unequal_group_sizes(probes):
    (_, qc), _ = both(True, True, check=False, probes=probes)
    v = np.asarray(qc["numerical_covariance"])
    assert qc["probe_groups"] == min(16, probes // 2)
    assert np.linalg.eigvalsh(v).min() > -1.0e-10
    assert np.all(np.diag(v) > 0)
    np.testing.assert_allclose(np.sqrt(np.diag(v)), [r["numerical_se"] for r in qc["working_rows"]])


@pytest.mark.parametrize("precision, fitted", [("double", True), ("single", False)])
def test_reused_bins_preserve_mask_and_measured_order(precision, fitted):
    y, x, family, features, _ = example()
    # Interleaved families, missing offspring, unequal bin counts and an
    # excluded pair. The sibling references include unmeasured children.
    keep = np.flatnonzero(np.arange(len(y)) % 7 != 1)
    features["rare"] = tuple(v[:71] for v in features["rare"])
    params = dict(probes=32, seed=13, excluded=[(3, 4), (5, 6)], precision=precision,
                  fitted_se=(40, 17) if fitted else None)
    raw, saved = (RandomizedFit(y[keep], x[keep], family[keep], features, **params) for _ in range(2))
    bins, counts = [], {}
    for name, (g, z) in features.items():
        counts[name] = len(g)
        bins.append((name, np.asfortranarray(g.T @ g / len(g)), z.T @ z / len(z)))
    saved.use_matrices(bins, counts, keep)
    saved.matrices.width = 11

    def read(consume):
        for name, (g, z) in features.items():
            consume(name, g[:, keep], z[:, keep])

    read(raw.add)
    ref, q1 = raw.finish(["common"], rare=["rare"], replay=read if fitted else None)
    h, q2 = saved.finish(["common"], rare=["rare"])
    assert q2["marker_counts"] == counts and q2["excluded_distinct_family_pairs"] == 2
    assert q2["marker_scans"] == 0 and q2["matrix_passes"] == 1 + int(fitted)
    tol = 2e-10 if precision == "double" else 2e-5
    assert h == pytest.approx(ref, abs=tol)
    for key in ("working_covariance", "numerical_covariance"):
        np.testing.assert_allclose(q1[key], q2[key], atol=tol)
    if fitted:
        np.testing.assert_allclose(q1["fitted_component_se"]["covariance"],
                                   q2["fitted_component_se"]["covariance"], atol=tol)


def test_snp_rhe_bundle_inputs_and_validations(tmp_path):
    import json
    from test_rdr import check
    from test_rdr_snp_pipeline import simulate_panel, rows
    from snipar.scripts.rdr import main

    check(tmp_path)
    simulate_panel(tmp_path)
    bundle = tmp_path / "G"
    raw = ["--vcf", str(tmp_path / "chip.vcf"), "--pedigree", str(tmp_path / "ped"),
           "--origins", str(tmp_path / "orig.bp")]
    main(["snp-grm", *raw, "--out", str(bundle)])
    ids = np.load(bundle / "ids.npy")
    keep = tmp_path / "keep"
    keep.write_text("".join(f"{i}\n" for i in ids[::-1] if i not in ids[::7]))
    trait = ["--phenotypes", str(tmp_path / "ph"), "--pheno", "y", "--keep", str(keep),
             "--covariates", "age", "--probes", "32", "--between-only", "--working-se"]
    main(["snp-rhe", *raw, *trait, "--out", str(tmp_path / "direct")])
    (tmp_path / "chip.vcf").unlink()
    (tmp_path / "orig.bp").unlink()
    cmd = ["snp-rhe", f"--matrices={bundle}", *trait]
    dest = tmp_path / "stored"
    main([*cmd, "--pedigree", str(tmp_path / "ped"), "--out", str(dest)])
    assert not (dest / "fitted_components.tsv").exists()
    meta = json.loads((dest / "manifest.json").read_text())
    assert meta["input_mode"] == "matrices" and meta["variants_read"] == 0
    assert meta["source_variants_read"] == 48 and meta["children"] == len(ids)
    assert meta["result"]["measured"] < len(ids) and "K" not in meta["bins"][0]
    for a, b in zip(rows(dest / "estimates.tsv"), rows(tmp_path / "direct/estimates.tsv"), strict=True):
        for key in ("h2", "se", "numerical_se"):
            assert float(a[key]) == pytest.approx(float(b[key]), abs=2e-6)
    with pytest.raises(FileExistsError):
        main([*cmd, "--out", str(dest)])
    out = tmp_path / "bad"
    for options in (["--min_maf", "0.05"], ["--vcf", "file"], ["--map", "map"], ["--no-auto-origins"]):
        with pytest.raises(SystemExit):
            main([*cmd, *options, "--out", str(out)])
    with pytest.raises(SystemExit):
        main(["snp-rhe", "--vcf", "file", *trait, "--out", str(out)])
    ped = tmp_path / "ped"
    ped.write_text("\n".join(ped.read_text().splitlines()[:-1]) + "\n")
    with pytest.raises(ValueError, match="pedigree differs"):
        main([*cmd, "--pedigree", str(ped), "--out", str(out)])
    matrix = np.load(bundle / "common/Q.npy", mmap_mode="r+")
    matrix[1, 2] += 1
    with pytest.raises(ValueError, match="Asymmetric"):
        main([*cmd, "--out", str(out)])
    assert not out.exists()
    matrix[1, 1] = np.nan
    with pytest.raises(ValueError, match="Nonfinite"):
        main([*cmd, "--out", str(out)])
    assert not out.exists()


@pytest.mark.parametrize("joint", [False, True])
@pytest.mark.parametrize("between", [False, True])
def test_two_scans_match_explicit_genomic_errors(tmp_path, joint, between):
    y, x, family, features, ibd = example()
    ibd = ibd if joint else None
    excluded = [(3, 4), (5, 6)]
    m = RandomizedFit(
        y,
        x,
        family,
        list(features),
        excluded=excluded,
        ibd=ibd,
        between_only=between,
        _orthogonal_check=True,
        fitted_se=(128, 27),
    )
    bins = []

    def read(consume):
        for k, (g, z) in features.items():
            for j in range(0, len(g), 11):
                consume(k, g[j : j + 11], z[j : j + 11])

    for k, (g, z) in features.items():
        bins.append((k, g.T @ g / len(g), z.T @ z / len(g)))
    read(m.add)
    h, q = m.finish(["common"], joint, rare=["rare"], replay=read, reweight=True)
    from snipar.rdr_snp_fit import estimate as full

    actual = full(
        y,
        x,
        family,
        bins,
        np.arange(len(y)),
        excluded,
        tmp_path,
        ["common"],
        ibd,
        between_only=between,
        fitted_total=joint,
        covariance_fit="phenotype",
        fitted_se=(["rare"], 128, 27),
        also_snp_only=joint,
        reweight=True,
    )[1]
    want = actual["fitted_component_se"]
    got = q["fitted_component_se"]
    assert got["trace"] == "exact" and got["feature_replay_verified"]
    assert got["coefficients"] == pytest.approx(want["coefficients"], abs=1.0e-9)
    assert got["parameters"] == want["parameters"]
    for a, b in zip(got["rows"], want["rows"]):
        assert a["h2"] == pytest.approx(b["h2"], abs=1e-9)
    np.testing.assert_allclose(got["covariance"], want["covariance"], atol=1.0e-9)
    if not between:
        np.testing.assert_allclose(
            got["reweighting"]["covariance"], want["reweighting"]["covariance"], atol=1.0e-9
        )


def test_replay_must_match():
    y, x, family, features, _ = example()
    g, z = features["common"]
    m = RandomizedFit(y, x, family, ["common"], fitted_se=(128, 82))
    m.add("common", g, z)
    with pytest.raises(ValueError, match="changed between scans"):
        m.finish(["common"], replay=lambda emit: emit("common", g, z + 0.01))


def test_trace_probes_do_not_change_point_estimates():
    y, x, family, features, ibd = example()

    def result(seed):
        m = RandomizedFit(y, x, family, ["common"], ibd=ibd, fitted_se=(73, seed))
        g, z = features["common"]
        m.add("common", g, z)
        return m.finish(["common"], True, replay=lambda emit: emit("common", g, z))

    h, q = result(41)
    h2, q2 = result(22)
    assert h == pytest.approx(h2)
    a, b = (v["fitted_component_se"] for v in (q, q2))
    assert a["trace"] == "rademacher" and a["probes"] == 73
    assert a["covariance"] != b["covariance"]
    assert all(item["trace_mcse"] > 0 for item in a["rows"])


@pytest.mark.parametrize("between,weighted", [(True, False), (False, True)])
@pytest.mark.parametrize("probes", [75, 128])
def test_redundant_trace_products(monkeypatch, between, weighted, probes):
    from snipar import rdr_snp_uncertainty as errors

    y, x, family, features, ibd = example()

    def run():
        m = RandomizedFit(
            y,
            x,
            family,
            list(features),
            ibd=ibd,
            between_only=between,
            _orthogonal_check=probes >= len(y),
            fitted_se=(probes, 490),
        )
        for key, values in features.items():
            m.add(key, *values)

        def read(cb):
            for k, v in features.items():
                cb(k, *v)

        result = m.finish(["common"], True, rare=["rare"], replay=read, reweight=weighted)
        return result[1]["fitted_component_se"]

    reduced = run()
    assert reduced["trace_directions"] == reduced["requested_trace_directions"] - 2
    monkeypatch.setattr(errors, "_trace_basis", lambda w, _: (w, None))
    explicit = run()
    assert explicit["trace_directions"] == explicit["requested_trace_directions"]
    np.testing.assert_allclose(reduced["covariance"], explicit["covariance"], atol=1.0e-12)
    np.testing.assert_allclose(
        [r["trace_mcse"] for r in reduced["rows"]],
        [r["trace_mcse"] for r in explicit["rows"]],
        atol=1.0e-10,
    )
    if weighted:
        np.testing.assert_allclose(
            reduced["reweighting"]["standard_weighted_covariance"],
            explicit["reweighting"]["standard_weighted_covariance"],
            atol=1.0e-12,
        )


def test_trace_basis_preserves_weak_but_distinct_directions():
    from snipar.rdr_snp_uncertainty import _trace_basis

    w = np.array([[1.0, 0.0, 0.0], [1.0, 1.0e-8, 0.0], [1.0, 1.0e-8, 1.0e-15]])
    np.testing.assert_equal(_trace_basis(w, np.ones(3))[0], w)
    np.testing.assert_equal(_trace_basis(w, [1.0, 1.0, 1.0e15])[0], w)
    assert _trace_basis(w, np.ones(3))[1] is None
