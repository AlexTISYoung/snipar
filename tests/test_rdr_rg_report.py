"""Check that only approved aggregate fields survive a local site report."""
import csv
import json

import pytest

from snipar import rdr_rg_meta as meta
from snipar.scripts.rdr import main


def fixture(path):
    path.mkdir()
    record = dict(
        format="snipar-snp-rg-v1",
        estimated=1,
        markers={"common": 100},
        target="snp_sum",
        between_only=True,
        common_roster=False,
        fixed_ibd=False,
        rosters=[{"local": "sensitive"}],
        covariates=["sensitive_local_field"],
    )
    (path / "qc.json").write_text(json.dumps(record))
    row = dict(
        trait1="sensitive1",
        trait2="sensitive2",
        n=1000,
        h2_1=-0.02,
        c12=0.08,
        h2_2=0.2,
        se_h2_1=0.1,
        se_h2_2=0.12,
        se_c12=0.07,
        cov_h1_c=0.001,
        cov_h1_h2=0.002,
        cov_c_h2=0.001,
        extra="sensitive",
    )
    with (path / "correlations.tsv").open("wt") as f:
        writer = csv.DictWriter(f, fieldnames=list(row), delimiter="\t")
        writer.writeheader()
        writer.writerow(row)


def request(root, study="S1", scope="genome", protocol="v2"):
    src = root / ("fit_" + study)
    names = root / "local.tsv"
    if not src.exists():
        fixture(src)
    names.write_text("local\ttrait\nsensitive1\tEA\nsensitive2\tBMI\n")
    return [
        "snp-rg-report",
        "--cohort",
        study,
        "--analysis",
        protocol,
        "--scope",
        scope,
        "--names",
        str(names),
        "--out",
        str(root / study),
        "--fit",
        str(src),
    ]


def test_minimal_report_and_meta(tmp_path):
    cmd = request(tmp_path)
    main(cmd)
    with pytest.raises(SystemExit):
        main(cmd)
    out = tmp_path / "S1"
    assert len(list(out.iterdir())) == 2
    assert not any("sensitive" in p.read_text() for p in out.iterdir())
    row = next(meta._rows(out / "correlations.tsv"))
    assert list(row) == list(meta.FIELDS)
    assert row["trait1"] == "EA" and row["trait2"] == "BMI"
    assert float(row["h2_1"]) == -0.02
    assert json.loads((out / "qc.json").read_text())["markers"] == ["common"]
    table = tmp_path / "sites.tsv"
    main(request(tmp_path, "S2"))
    table.write_text("cohort\tresults\nS1\tS1\nS2\tS2\n")
    main(["snp-rg-meta", "--sites", str(table), "--out", str(tmp_path / "all")])
    assert next(meta._rows(tmp_path / "all" / "pooled.tsv"))["nonpositive_sites"] == "2"
    main(request(tmp_path, "S3", protocol="v3"))
    main(request(tmp_path, "S4", scope="pilot"))
    for k, needle, path in (("S3", "protocols", "S3"), ("S4", "genome", "S4"), ("S5", "cohort", "S2")):
        table.write_text(f"cohort\tresults\nS1\tS1\n{k}\t{path}\n")
        with pytest.raises(ValueError, match=needle):
            meta.read_sites(table)


def test_reject_malformed_or_sensitive(tmp_path):
    cmd = request(tmp_path)
    root = tmp_path / "S1"
    with pytest.raises(SystemExit):
        main(cmd + ["--min-n", "1001"])
    for bad in ["../bad", "", "EA", "=1.2", " space"]:
        (tmp_path / "local.tsv").write_text(f"local\ttrait\nsensitive1\tEA\nsensitive2\t{bad}\n")
        with pytest.raises(SystemExit):
            main(cmd)
    cmd = request(tmp_path)
    raw = tmp_path / "fit_S1" / "correlations.tsv"
    raw.write_text(raw.read_text().replace("0.002", "10"))
    with pytest.raises(SystemExit):
        main(cmd)
    assert not root.exists()


def test_inventory(tmp_path):
    cmd = request(tmp_path, scope="inventory")
    with pytest.raises(SystemExit):
        main(cmd)
    plan = tmp_path / "pairs.json"
    rec = dict(
        trait1="sensitive1",
        trait2="sensitive2",
        measured=600,
        measured_pairs=200,
        groups={k: dict(measured=v) for k, v in zip("SDT", (400, 125, 75))},
        marker_planning=dict(
            sib_correlation=0.25,
            information_times_effective_markers=dict(
                no_one_parent_phase=100, complete_one_parent_phase=300
            ),
        ),
    )
    plan.write_text(json.dumps(dict(trait_pairs=[rec])))
    main(cmd[:-2] + ["--plan", str(plan)])
    row = next(meta._rows(tmp_path / "S1" / "inventory.tsv"))
    assert row["S"] == "400" and row["sibling_pairs"] == "200"
    assert float(row["information_full_phase"]) == 300.0
