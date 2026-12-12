"""Preflight counts include unmeasured genotyped siblings as references."""
import json
import pytest
from snipar.scripts.rdr import main


def inputs(tmp_path):
    ped = tmp_path / "families"
    ped.write_text(
        "family_id\tchild_id\tmother_id\tfather_id\tblock_id\n"
        "a\tfirst_one\tma\tpa\tb1\na\tfirst_two\tma\tpa\tb1\n"
        "b\tsecond_one\tfirst_one\tpb\tb1\n"
        "c\tthird_one\tmc\tpc\tb2\nc\tthird_two\tmc\tpc\tb2\n"
    )
    gen = tmp_path / "typed"
    gen.write_text("id\nfirst_one\nfirst_two\nsecond_one\nthird_one\nthird_two\nmc\npc\n")
    ph = tmp_path / "y"
    ph.write_text(
        "id\ty\tz\nfirst_one\t0.4\t0\nfirst_two\t.\t0.8\nsecond_one\t2\t1\n"
        "third_one\t8\t.\nthird_two\t1\t.\n"
    )
    mask = tmp_path / "mask"
    mask.write_text("chrom\tstart_cm\tend_cm\n1\t0\t10\n")
    return [
        "plan",
        "--pedigree",
        str(ped),
        "--genotyped",
        str(gen),
        "--phenotypes",
        str(ph),
        "--traits",
        "y",
        "z",
        "--mask",
        str(mask),
        "--out",
        str(tmp_path / "data.json"),
    ]


def test_contrasts_and_eligible_counts(tmp_path):
    main(inputs(tmp_path))
    raw = (tmp_path / "data.json").read_text()
    assert "first_one" not in raw and "second_one" not in raw
    d = json.loads(raw)
    assert d["genotyped_offspring"] == 5 and d["matrix_input_bytes"] == 8 * 8 * 25
    y, z = map(d["traits"].get, ("y", "z"))
    assert y["groups"]["S"]["measured"] == 1 and y["groups"]["S"]["pairs"] == 0
    assert y["groups"]["T"]["pairs"] == y["measured_pairs"] == 1
    assert y["eligible_between_child_pairs"] == dict(SS=0, SD=0, ST=2, DD=0, DT=2, TT=0)
    assert y["after_origin_policy"]["measured"] == 3 and y["measured_excluded_without_origin"] == 1
    assert z["measured"] == 3 and z["sibship_contrasts"] == 1
    assert z["eligible_between_child_pairs"]["SD"] == 0
    assert y["storage_bytes"]["one_dense_double"] == 8 * 16
    with pytest.raises(SystemExit):
        main(inputs(tmp_path))  # Never overwrite a prior plan.


def test_duo_support_after_origin_filter(tmp_path):
    args = inputs(tmp_path)
    ori = tmp_path / "origin"
    ori.write_text(
        "child_id\tparent_id\tchrom\tstart_cm\tend_cm\thap\nsecond_one\tfirst_one\t1\t2\t7\t1\n"
    )
    main([*args, "--origins", str(ori)])
    y = json.loads((tmp_path / "data.json").read_text())["traits"]["y"]
    assert y["one_parent_map_coverage"] == 0.5
    assert y["measured_excluded_without_origin"] == 0
    assert y["after_origin_policy"]["groups"]["D"]["measured"] == 1


def test_relative_marker_information(tmp_path):
    main([*inputs(tmp_path), "--effective-markers", "20000", "--sib-correlation", "0.3"])
    traits = json.loads((tmp_path / "data.json").read_text())["traits"]
    y = traits["y"]["marker_planning"]
    p = y["information_times_effective_markers"]
    # First family has an unmeasured sibling, the second an overlapping
    # singleton duo. The third family is two fully observed trios.
    c = 1 / (2 * 0.7)
    full = c + 0.5 / 1.3
    assert p["unweighted_sibling_pairs"] == 0
    assert p["measured_siblings"] == 0
    assert p["genotyped_siblings"] == pytest.approx(0.25 * c)
    assert p["no_one_parent_phase"] == pytest.approx(0.25 * full)
    assert p["complete_one_parent_phase"] == pytest.approx(0.5 * full)
    assert y["approximate_null_se"]["complete_one_parent_phase"] == pytest.approx(
        (20000 / (0.5 * full)) ** 0.5
    )
    assert y["approximate_null_se"]["measured_siblings"] is None
    assert all(v is None for v in y["relative_to_unweighted_sibling_pairs"].values())
    z = traits["z"]["marker_planning"]
    assert not any(z["information_times_effective_markers"].values())


@pytest.mark.parametrize(
    "option,value",
    [
        ("--effective-markers", "inf"),
        ("--effective-markers", "0"),
        ("--sib-correlation", "1"),
        ("--sib-correlation", "nan"),
    ],
)
def test_invalid_power_model(tmp_path, option, value):
    with pytest.raises(SystemExit):
        main([*inputs(tmp_path), option, value])


def test_power_formula_matches_direct_covariance():
    import numpy as np
    from snipar.rdr_plan import family_information

    for k in range(1, 9):
        for m in range(1, k + 1):
            for p in (0, 1, 2):
                for rho in (0, 0.2, 0.5, 0.9):
                    eye = np.eye(k)
                    c = eye - np.ones_like(eye) / k
                    h = 0.25 * (p * eye + (2 - p) * c @ c)[:m, :m]
                    w = (1 - rho) * np.eye(m) + rho
                    assert np.trace(np.linalg.solve(w, h)) == pytest.approx(
                        family_information(m, k, p, rho)
                    )


def test_sibling_plan_matches_explicit_trace():
    import numpy as np
    from snipar.rdr_plan import sibling_information

    rng = np.random.default_rng(45)
    for sizes in ([2], [3], [2, 3, 5], [1, 2, 2, 2], [1, 2, 3, 1, 4]):
        rho = rng.uniform(0.1, 0.7)
        names = np.repeat(np.arange(len(sizes)), sizes)
        names = names[np.repeat(np.array(sizes) > 1, sizes)]
        eye = np.eye(len(names))
        home = (names[:, None] == names[None, :]).astype(float)
        precision = np.linalg.inv((1 - rho) * eye + rho * home)

        def ip(a, b):
            return 0.5 * np.trace(precision @ a @ precision @ b)

        nuisance = [eye, home]
        a = np.array([[ip(x, y) for x in nuisance] for y in nuisance])
        full = adj = 0.0
        for i, j in zip(*np.triu_indices(len(names), 1)):
            if names[i] != names[j]:
                continue
            edge = np.zeros_like(home)
            edge[i, j] = edge[j, i] = 0.037
            cross = np.array([ip(x, edge) for x in nuisance])
            full += ip(edge, edge)
            adj += ip(edge, edge) - cross @ np.linalg.solve(a, cross)
        r = sibling_information(sizes, rho, 0.037)
        assert r["known_variance_information"] == pytest.approx(full)
        assert r["null_information"] == pytest.approx(adj)


def test_null_pair_planning_and_small_counts(tmp_path):
    from snipar.rdr_plan import sibling_information

    for rho in [0.0, 0.25, 0.6]:
        n = 25000
        z = sibling_information([2] * n, rho, 0.037)
        i = (n - 1) * 0.037**2 * 0.5 * ((1 - rho) ** -2 + (1 + rho) ** -2)
        assert z["approximate_null_se"] == pytest.approx(i**-0.5)
    assert sibling_information([1, 1, 1], 0.2, 0.03)["approximate_null_se"] is None
    for bad in [0, -0.1, 0.7, float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            sibling_information([2] * 10, 0.2, bad)
    main([*inputs(tmp_path), "--sibling-ibd-sd", ".037", "--sib-correlation", ".35"])
    d = json.loads((tmp_path / "data.json").read_text())["traits"]["y"]
    assert d["sibling_planning"]["measured_pairs"] == 1
    assert d["sibling_planning"]["approximate_null_se"] is None
    assert d["sibling_planning"] == d["after_origin_policy"]["sibling_planning"]


def test_planned_cross_trait_overlap_and_no_pairs(tmp_path):
    args = inputs(tmp_path)
    main([*args, "--rg-model", ".08", ".2", "-.08", "-.12", "--effective-markers", "55000"])
    data = json.loads((tmp_path / "data.json").read_text())
    q = data["trait_pairs"][0]
    assert q["measured"] == 2 and q["measured_pairs"] == 0
    # The only two measured participants are parent and child.
    assert all(v is None for v in q["projections"].values())
    with pytest.raises(SystemExit):
        main([*args, "--rg-model", ".1", ".2", "0", "0"])


def test_planning_sampling_covariance_gaussian_rows():
    import numpy as np
    from snipar.rdr_plan import correlation_plan

    # Independent markers and fixed effects. Simulate the off-diagonal
    # moment directly, including shared-row terms and both Wick pairings.
    n, m = 12, 7
    g = np.array([[0.30, 0.12], [0.12, 0.40]])
    y = np.array([[1.0, 0.30], [0.30, 1.0]])
    beta = np.zeros((m, 2))
    beta[:2] = np.linalg.cholesky(g).T
    root = np.linalg.cholesky(y - g)
    rng = np.random.default_rng(170319)
    samples = []
    for t in range(40):
        x = rng.normal(size=(1000, n, m))
        values = x @ beta + rng.normal(size=(1000, n, 2)) @ root.T
        f = x.transpose(0, 2, 1) @ values
        within = (np.sum(x * x, axis=2)[:, :, None] * values).transpose(0, 2, 1) @ values
        points = (f.transpose(0, 2, 1) @ f - within) / (n * (n - 1))
        samples.extend(points[:, [0, 0, 1], [0, 1, 1]])
    actual = np.cov(np.asarray(samples).T)
    ref = correlation_plan(n * (n - 1), m, 0.3, 0.4, 0.12 / np.sqrt(0.12), 0.3)
    np.testing.assert_allclose(actual, ref["covariance"], atol=0.004, rtol=0.024)
    assert ref["equivalent_rows"] == n
    assert correlation_plan(0, m, 0.25, 0.35, 0.4, 0.2) is None
    with pytest.raises(ValueError, match="residual"):
        correlation_plan(1000, m, 0.9, 0.9, 0.92, -0.5)
    with pytest.raises(ValueError, match="assumed"):
        correlation_plan(1000, m, 0.0, 0.9, 0.92, -0.5)


def test_joint_ibd_forecast_and_phase_mask(tmp_path):
    args = inputs(tmp_path)
    main(
        [
            *args,
            "--sibling-ibd-sd",
            ".037",
            "--sib-correlation",
            ".30",
            "--ibd-information-per-million",
            ".2",
        ]
    )
    row = json.loads((tmp_path / "data.json").read_text())["traits"]["y"]
    assert row["sibling_planning"]["null_information"] == 0
    # One unphenotyped sibling reference and one isolated duo with one
    # direct-lineage exclusion. The third family has two measured trios.
    t = 0.5 / 0.7 + 0.5 / 1.3
    a = row["ibd_planning"]["designs"]
    assert a["complete_one_parent_phase"]["between_information"] == pytest.approx(0.2e-6 * 0.5 * t)
    assert a["complete_one_parent_phase"]["approximate_null_se"] == pytest.approx(
        (0.2e-6 * 0.5 * t) ** (-0.5)
    )
    assert a["no_one_parent_phase"]["eligible_products"] == pytest.approx(0.25 * t)
    b = row["after_origin_policy"]["ibd_planning"]["designs"]
    assert b["complete_one_parent_phase"]["total_information"] == pytest.approx(0.2e-6 * 0.25 * t)


@pytest.mark.parametrize("value", ["nan", "-0.01", "inf"])
def test_refuse_invalid_ibd_calibration(tmp_path, value):
    args = inputs(tmp_path)
    with pytest.raises(SystemExit):
        main([*args, "--ibd-information-per-million", value, "--sibling-ibd-sd", ".037"])
    with pytest.raises(SystemExit):
        main([*args, "--ibd-information-per-million", ".2"])


def screen_args(tmp_path):
    args = inputs(tmp_path)
    return ["screen", *args[1:7], "--out", str(tmp_path / "local")]


def test_screen_same_counts_as_plan(tmp_path):
    import csv

    args = screen_args(tmp_path)
    opts = [
        "--sib-correlation",
        "0.35",
        "--sibling-ibd-sd",
        ".037",
        "--ibd-information-per-million",
        ".1",
        "--effective-markers",
        "55000",
    ]
    main([*args, "--min-n", "2", *opts])
    main([*inputs(tmp_path), "--trait-pairs", *opts])
    local = tmp_path / "local"
    assert not any("first_one" in f.read_text() for f in local.iterdir())
    screen_summary = json.loads((local / "screen.json").read_text())
    roster = screen_summary["all_genotyped_offspring"]
    assert screen_summary["genotyped_people"] >= roster
    assert screen_summary["packed_pair_bytes_upper_bound"] == 25 * roster * (roster - 1) // 2
    assert (local / "eligible_traits.txt").read_text() == "y\nz\n"
    assert (local / "pairs.tsv").read_text() == "trait1\ttrait2\ny\tz\n"
    ref = json.loads((tmp_path / "data.json").read_text())

    def read(name):
        return list(csv.DictReader((local / name).read_text().splitlines(), delimiter="\t"))

    for d in read("traits.tsv"):
        row = ref["traits"][d["trait"]]
        assert int(d["n"]) == row["measured"]
        assert int(d["bytes_one_contrast_array"]) == 8 * int(d["contrasts"]) ** 2
        assert int(d["bytes_one_trio_array"]) == 8 * int(d["T"]) ** 2
        assert float(d["products"]) == pytest.approx(
            row["marker_planning"]["information_times_effective_markers"][
                "complete_one_parent_phase"
            ]
        )
        expected = row["ibd_planning"]["designs"]["complete_one_parent_phase"][
            "approximate_null_se"
        ]
        if expected is None:
            assert d["ibd_se"] == ""
        else:
            assert float(d["ibd_se"]) == pytest.approx(expected)
    item = read("intersections.tsv")[0]
    assert item["n"] == "2" and item["products"] == "0.0" and not item["ibd_se"]
    with pytest.raises(SystemExit):
        main(args)


def test_screen_filters_by_participant_and_intersection(tmp_path):
    import csv

    args = screen_args(tmp_path)
    (tmp_path / "y").write_text(
        "id\ty\tz\ta\tb\tage\nfirst_one\t1\t0\t.\t2\t61\nfirst_two\t0\t.\t.\t2\t34\n"
        "second_one\t1\t.\t2\t2\t35\nthird_one\t.\t1\t.\t2\t37\nthird_two\t0\t1\t4\t2\tNA\n"
    )
    main([*args, "--covariates", "age", "--min-n", "2"])
    local = tmp_path / "local"
    out = list(csv.DictReader((local / "traits.tsv").read_text().splitlines(), delimiter="\t"))
    assert [r["status"] for r in out] == ["eligible", "eligible", "below_minimum", "constant"]
    assert out[0]["cases"] == "2" and out[0]["n"] == "3"
    assert (local / "eligible_traits.txt").read_text() == "y\nz\n"
    assert (local / "pairs.tsv").read_text() == "trait1\ttrait2\n"
    assert json.loads((local / "screen.json").read_text())["pairs"] == 0


def test_screen_wide_packed_masks_and_large_sibships(tmp_path):
    import csv, numpy as np
    from snipar.rdr_plan import _marker_plan

    rng = np.random.default_rng(199603)
    n = 3000
    names = [f"v{i}" for i in range(19)]
    ids = [f"c{j}" for j in range(n)]
    seen = rng.random((n, len(names))) < 0.7
    cov = rng.random(n) < 0.9
    args = screen_args(tmp_path)
    (tmp_path / "typed").write_text("id\n" + "\n".join(ids) + "\n")
    (tmp_path / "families").write_text(
        "family_id\tchild_id\tmother_id\tfather_id\tblock_id\n"
        + "".join(f"f{j//3}\t{k}\tm{j//3}\tp{j//3}\tf{j//3}\n" for j, k in enumerate(ids))
    )
    with (tmp_path / "y").open("w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["id", "age", *names])
        for j, k in enumerate(ids):
            w.writerow([k, 40 if cov[j] else ".", *[j if ok else "NA" for ok in seen[j]]])
    main([*args, "--covariates", "age", "--min-n", "600"])
    local = tmp_path / "local"
    rows = list(
        csv.DictReader((local / "intersections.tsv").read_text().splitlines(), delimiter="\t")
    )
    fam = np.repeat(np.arange(n // 3), 3)
    assert len(rows) == 171
    for r in rows[::13]:
        good = seen[:, names.index(r["trait1"])] & seen[:, names.index(r["trait2"])] & cov
        counts = _marker_plan(fam, dict.fromkeys(range(n // 3), 0), good, [], 0.3, None)
        ref = counts["information_times_effective_markers"]
        assert int(r["n"]) == int(good.sum())
        assert float(r["products"]) == pytest.approx(ref["complete_one_parent_phase"])
        assert float(r["products_siblings"]) == pytest.approx(ref["measured_siblings"])


def test_screen_invalid_no_partial_files(tmp_path):
    args = screen_args(tmp_path)
    (tmp_path / "y").write_text("id\ta\nfirst_one\tbad\n")
    with pytest.raises(SystemExit):
        main(args)
    assert not (tmp_path / "local").exists()
    (tmp_path / "y").write_text("id\ta\nfirst_one\t1\nfirst_one\t1\n")
    with pytest.raises(SystemExit):
        main(args)
    (tmp_path / "y").write_text("id\ta\nfirst_one\t1\nfirst_two\t0\n")
    main([*args, "--no-pairs", "--min-n", "2"])
    assert (tmp_path / "local/eligible_traits.txt").read_text() == "a\n"
    assert not (tmp_path / "local/pairs.tsv").exists()
