"""Private ancestry composition uses observed pair endpoints, with no pedigree expansion."""
import gzip
from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest


root = Path(__file__).resolve().parents[1]
base = root / "examples/wfadmix" if (root / "examples/wfadmix").exists() else root
spec = spec_from_file_location("ancestry_composition", base / "scripts/ancestry_composition.py")
composition = module_from_spec(spec)
spec.loader.exec_module(composition)


def _inputs(work):
    pairs, ancestry, families = (work / name for name in ("relationships.kin0", "ancestry.tsv", "families.tsv"))
    pairs.write_text("ID1\tID2\tInfType\n10001\t10002\tPO\n10002\t10001\tPO\n"
                     "10001\t10003\tPO\n10002\t10003\tFS\n10004\t10005\tFS\n"
                     "10003\t10006\tPO\n10004\t10007\tPO\n10008\t10009\tDup/MZ\n")
    ancestry.write_text("research_id\tancestry_pred_other\tancestry_pred\n"
                        "10001\tafr\tafr\n10002\tafr\tafr\n10003\teur\teur\n10004\toth\tmid\n"
                        "10005\tamr\tamr\n10006\t\teas\n10008\tsas\tsas\n")
    families.write_text("family\tchild\tparent1\tparent2\n"
                        "f1\t10002\t10001\t0\nf1\t10003\t10001\tNA\nf1\t10005\t10001\t.\n")
    return pairs, ancestry, families


def test_aggregate_only_unique_participants_and_pairs(tmp_path, capsys):
    pairs, ancestry, _ = _inputs(tmp_path)
    out = tmp_path / "report.json"
    args = ["--pairs", str(pairs), "--ancestry", str(ancestry), "--out", str(out)]
    composition.main(args)
    assert not capsys.readouterr().out
    text = out.read_text()
    assert not any(str(i) in text for i in range(10001, 10010))
    data = json.loads(text)
    assert data["unique_people"] == 7 and data["unique_pairs"] == 6
    assert data["groups"]["AFR"] == dict(count=2, proportion=2/7)
    assert all(data["groups"][key]["count"] == 1 for key in ("MISSING", "UNASSIGNED", "OTH"))
    assert sum(v["proportion"] for v in data["groups"].values()) == pytest.approx(1)
    assert data["pairs"]["PO"]["unique_pairs"] == 4
    assert data["pairs"]["FS"]["unique_pairs"] == 2
    comp = data["pairs"]["all"]["composition"]
    assert [comp[k]["count"] for k in ("same_group","different_group","includes_oth","missing_or_unassigned")] == [1,2,1,2]
    assert data["qc"]["repeated_pair_rows"] == 1
    assert out.stat().st_mode & 0o077 == 0
    with pytest.raises(FileExistsError):
        composition.main(args)


def test_real_edges_only_when_restricting_to_families(tmp_path):
    pairs, ancestry, families = _inputs(tmp_path)
    report = composition.summarize(pairs, ancestry, families=families)
    # A co-listed child without an observed link in the restricted roster adds no pair.
    assert report["unique_people"] == 3 and report["unique_pairs"] == 3
    assert report["pairs"]["FS"]["unique_pairs"] == 1
    keep = tmp_path / "ids.txt"
    keep.write_text("10001\n10003\n")
    report = composition.summarize(pairs, ancestry, families=families, genotyped=keep)
    assert report["unique_people"] == 2 and report["unique_pairs"] == 1
    assert report["pairs"]["FS"]["composition"]["same_group"]["proportion"] is None


def test_label_override_compressed_workbench_format(tmp_path):
    _, ancestry, _ = _inputs(tmp_path)
    path = tmp_path / "pairs.tsv.gz"
    with gzip.open(path, "wt") as out:
        out.write("i.s\tj.s\tkin\tking\n10004\t10005\t.25\tFS\n10006\t10007\t.25\t\n")
    report = composition.summarize(path, ancestry, label="ancestry_pred")
    assert report["unique_people"] == 2 and report["groups"]["MID"]["proportion"] == .5
    assert report["pairs"]["all"]["composition"]["different_group"]["count"] == 1


@pytest.mark.parametrize("invalid", ["cutoff", "conflict", "self", "unknown", "duplicate", "code"])
def test_refuses_unverified_or_ambiguous_inputs(tmp_path, invalid):
    pairs, ancestry, _ = _inputs(tmp_path)
    if invalid == "cutoff":
        pairs.write_text("i.s\tj.s\tkin\n10001\t10002\t.25\n")
    elif invalid in {"conflict", "self", "unknown"}:
        pairs.write_text(pairs.read_text() + {"conflict":"10002\t10001\tFS\n","self":"10002\t10002\tPO\n",
                                             "unknown":"10001\t0\tPO\n"}[invalid])
    else:
        if invalid == "code":
            ancestry.write_text(ancestry.read_text().replace("afr", "invalid"))
        else:
            ancestry.write_text(ancestry.read_text() + "10001\teur\teur\n")
    with pytest.raises(ValueError):
        composition.summarize(pairs, ancestry)


@pytest.mark.parametrize("has_label", [True, False])
def test_driver_v9_reports_before_training(tmp_path, has_label):
    """Supply synthetic intake and plan outputs. Exercise the actual reporting step."""
    pairs, ancestry, families = _inputs(tmp_path)
    release, out = tmp_path / "demo v9", tmp_path / "private output"
    path = release / "wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv"
    path.parent.mkdir(parents=True)
    path.write_text(ancestry.read_text() if has_label else "research_id\tpca_features\n10001\t[]\n")
    py, pgs = tmp_path / "py", tmp_path / "pgs"
    py.write_text('''#!/bin/sh
case "$1" in */v9_height.py|*/workbench_v9.py) exit 0;; esac
exec "$INTERPRETER" "$@"
''')
    pgs.write_text('''#!/bin/sh
set -eu
[ "$1" = "--transmission" ]
shift
case "$1 $2" in
    "workbench pipeline")
        mkdir "$OUT/king" "$OUT/roster"
        cp "$PAIRS" "$OUT/king/relationships.kin0"
        cp "$FAMILIES" "$OUT/roster/families.tsv" ;;
    "learn fit")
        mkdir "$OUT/model"
        echo '{"sources":["C1"]}' > "$OUT/model/diagnostics.json" ;;
    *) exit 1 ;;
esac
''')
    for tool in (py, pgs):
        tool.chmod(0o700)
    env = dict(PATH=os.environ["PATH"], INTERPRETER=sys.executable, PYTHON=str(py),
               SNIPAR_PGS=str(pgs), PAIRS=str(pairs), FAMILIES=str(families), OUT=str(out))
    subprocess.run(["bash", base / "scripts/workbench_pipeline.sh", "v9", release, "unused.zip", out],
                   check=True, env=env)
    assert (out / "NO_CONTRAST").is_file()
    first, retained = out / "first_degree.json", out / "retained_first_degree.json"
    unavailable = out / "ancestry_composition_unavailable.txt"
    if has_label:
        assert json.loads(first.read_text())["unique_people"] == 7
        assert json.loads(retained.read_text())["unique_people"] == 3
        assert not unavailable.exists()
    else:
        assert not first.exists() and not retained.exists()
        assert "ancestry_pred_other" in unavailable.read_text()
