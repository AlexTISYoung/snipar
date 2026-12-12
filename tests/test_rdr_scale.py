"""End-to-end cross-fitting and binary outcome eligibility for GRDR."""
import csv
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.special import expit

from snipar.rdr_scale import adjust
from snipar.scripts.rdr import main


def inputs(d, n=640):
    rng = np.random.default_rng(1611)
    pc = np.repeat(rng.standard_normal(n // 2), 2)
    age = rng.standard_normal(n)
    a = age + pc + np.exp(0.4 * pc) * rng.standard_normal(n)
    b = (rng.random(n) < expit(-1 + 0.3 * age + 0.5 * pc)).astype(int)
    c = list(a)
    c[::16] = ["NA"] * len(c[::16])
    ids = [f"p{i}" for i in range(n)]
    (d / "gen").write_text("id\n" + "\n".join(ids) + "\n")
    (d / "ped").write_text(
        "family_id\tchild_id\tmother_id\tfather_id\tblock_id\n"
        + "".join(f"f{i//2}\t{k}\tm{i//2}\td{i//2}\tb{i//4}\n" for i, k in enumerate(ids))
    )
    with (d / "raw").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "age", "pc", "a", "b"])
        w.writerows(zip(ids, age, pc, c, b))
    return ["--pedigree", str(d / "ped"), "--genotyped", str(d / "gen"), "--phenotypes", str(d / "raw")]


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_actual_collaboration_thresholds_on_each_intersection(tmp_path):
    # Exactly 1000 cases, of which one is missing the quantitative phenotype.
    args = inputs(tmp_path, 5024)
    with (tmp_path / "raw").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "binary", "too_few", "level", "missing_one", "other", "coded_12"])
        for i in range(5024):
            w.writerow(
                [
                    f"p{i}",
                    int(i < 1000),
                    int(i < 999),
                    i,
                    i if i else "NA",
                    int(500 <= i < 2000),
                    1 + (i < 1000),
                ]
            )
    screen = tmp_path / "screen"
    main(["screen", *args, "--min-cases", "1000", "--out", str(screen)])
    traits = {r["trait"]: r for r in table(screen / "traits.tsv")}
    assert traits["binary"]["cases"] == "1000"
    assert traits["binary"]["controls"] == "4024"
    assert traits["too_few"]["status"] == "below_case_minimum"
    assert traits["coded_12"]["status"] == "check_binary_coding"
    pairs = {(r["trait1"], r["trait2"]): r for r in table(screen / "intersections.tsv")}
    assert ("binary", "missing_one") not in pairs
    assert pairs["binary", "other"]["cases1"] == "1000"
    assert pairs["binary", "other"]["cases2"] == "1500"
    assert pairs["missing_one", "other"]["controls2"] == "3523"
    assert ("level", "missing_one") in pairs
    assert json.loads((screen / "screen.json").read_text())["pairs_removed_for_case_counts"] == 1


@pytest.mark.parametrize("binary", [False, True])
def test_whole_held_out_families_do_not_train_their_predictors(binary):
    rng = np.random.default_rng(307)
    n = 1200
    block = np.repeat(np.arange(n // 4), 4)
    folds = block % 5
    pc = np.repeat(rng.standard_normal(n // 4), 4)
    x = np.column_stack((np.ones(n), pc))
    if binary:
        y = (rng.random(n) < expit(pc - 0.6)).astype(float)
    else:
        y = pc + rng.standard_normal(n) * np.exp(0.4 * pc)
    hold = folds == 1
    changed = np.where(hold, 1 - y if binary else y + 11, y)
    r, sd = adjust(y, x, x, folds, binary=binary)
    r1, sd1 = adjust(changed, x, x, folds, binary=binary)
    np.testing.assert_allclose((y - r)[hold], (changed - r1)[hold], atol=1e-12)
    np.testing.assert_allclose(sd[hold], sd1[hold])
    assert 0.8 < np.mean((r / sd) ** 2) < 1.2
    if binary:
        np.testing.assert_allclose(sd**2, (y - r) * (1 - y + r))
    else:
        assert np.corrcoef(pc, np.log(sd))[0, 1] > 0.97


def test_standardize_outputs_constant_risk_pearson_residuals():
    y = np.tile([0, 1, 0, 0], 15)
    x = np.ones((len(y), 1))
    r, sd = adjust(y, x, x, np.repeat(np.arange(5), 12), binary=True)
    np.testing.assert_allclose(r, y - 0.25)
    np.testing.assert_allclose(sd, np.sqrt(0.25 * 0.75))
    with pytest.raises(ValueError, match="cases and controls"):
        adjust(np.zeros_like(y), x, x, np.repeat(np.arange(5), 12), binary=True)
    with pytest.raises(ValueError, match="separation"):
        adjust(y, np.column_stack((x, y)), x, np.repeat(np.arange(5), 12), binary=True)


def test_scaled_panel_and_subset_use_no_repeated_adjustment(tmp_path, capsys):
    raw = inputs(tmp_path)
    src, scaled = tmp_path / "screen", tmp_path / "scaled"
    main(
        [
            "screen",
            *raw,
            "--out",
            str(src),
            "--covariates",
            "age",
            "pc",
            "--min-n",
            "400",
            "--min-cases",
            "100",
        ]
    )
    args = ["standardize", *raw, "--screen", str(src)]
    main([*args, "--pcs", "pc", "--out", str(scaled)])
    rows = table(scaled / "phenotypes.tsv")
    assert len(rows) == 640 and set(rows[0]) == {"id", "a", "b"}
    assert sum(r["a"] == "NA" for r in rows) == 40
    stats = table(scaled / "diagnostics.tsv")
    assert [r["model"] for r in stats] == ["linear_log_variance", "logistic"]
    assert [int(r["n"]) for r in stats] == [600, 640]
    assert all(0.7 < float(s["mean_z_squared"]) < 1.3 for s in stats)
    assert int(stats[1]["cases"]) + int(stats[1]["controls"]) == 640
    scale = json.loads((scaled / "adjustment.json").read_text())
    assert scale["mean_covariates"] == ["age", "pc"]
    assert scale["scale"] == "mean_sd_adjusted"
    assert not any(x.name == "work" for x in scaled.iterdir())
    assert not (scaled.stat().st_mode & 0o077)
    dest = tmp_path / "panel"
    path = Path(__file__).parents[1] / "examples" / "rdr_meta" / "run_panel.py"
    spec = importlib.util.spec_from_file_location("run_panel", path)
    driver = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(driver)
    m = tmp_path / "matrices"
    m.mkdir()
    (m / "manifest.json").write_text('{"bins":["all"]}')
    (tmp_path / "design").touch()
    opts = [
        "--screen",
        str(src),
        "--adjusted",
        str(scaled),
        "--matrices",
        str(m),
        "--design",
        str(tmp_path / "design"),
        "--out",
        str(dest),
        "--preview",
    ]
    driver.panel(driver.arguments(opts))
    output = capsys.readouterr().out
    assert "--covariates" not in output and output.count(str(scaled / "phenotypes.tsv")) == 5
    assert output.count("snp-rg ") == 1 and not dest.exists()
    prevalences = tmp_path / "risks"
    prevalences.write_text("trait\tprevalence\nb\t0.19\n")
    driver.panel(driver.arguments([*opts, "--population-prevalences", str(prevalences)]))
    output = capsys.readouterr().out
    assert output.count("--population-prevalences") == 5
    driver.panel(driver.arguments([*opts, "--no-liability"]))
    assert capsys.readouterr().out.count("--no-liability") == 5
    for name in ["a", "wrong"]:
        prevalences.write_text(f"trait\tprevalence\n{name}\t.1\n")
        with pytest.raises(ValueError, match="0/1"):
            driver.panel(driver.arguments([*opts, "--population-prevalences", str(prevalences)]))
    (scaled / "phenotypes.tsv").write_text("id\n")
    with pytest.raises(ValueError, match="do not match"):
        driver.panel(driver.arguments(opts))
    bad = tmp_path / "failed"
    with pytest.raises(SystemExit):
        main([*args, "--out", str(bad), "--pcs", "missing"])
    assert not bad.exists()


def test_center_only_subset_and_invalid_screen(tmp_path):
    raw = inputs(tmp_path)
    src, dst = tmp_path / "screen", tmp_path / "adjusted"
    main(["screen", *raw, "--out", str(src), "--covariates", "age", "pc", "--min-n", "400", "--no-pairs"])
    subset = tmp_path / "one"
    subset.write_text("b\n")
    command = [
        "standardize",
        *raw,
        "--screen",
        str(src),
        "--traits",
        str(subset),
        "--pcs",
        "pc",
        "--center-only",
    ]
    main([*command, "--out", str(dst)])
    assert all(-1 < float(r["b"]) < 1 for r in table(dst / "phenotypes.tsv"))
    assert json.loads((dst / "adjustment.json").read_text())["scale"] == "mean_adjusted"
    (src / "eligible_traits.txt").write_text("ineligible\n")
    with pytest.raises(SystemExit):
        main([*command, "--out", str(tmp_path / "bad")])
