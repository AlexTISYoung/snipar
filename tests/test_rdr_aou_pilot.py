"""All of Us pilot selection and WGS driver inputs."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples/rdr_aou"))
from v9_height import select_pilot


def test_complete_components_survive_order_and_id_reversal(tmp_path):
    kin = tmp_path / "kin.tsv"
    edges = [("1","2",.24), ("2","3",.11), ("3","X",.25), ("4","5",.2),
             ("6","7",.2), ("3","4",.09)]
    ids = set("123456789")
    def cohort(links):
        kin.write_text("i.s\tj.s\tkin\n" + "".join(f"{a}\t{b}\t{k}\n" for a,b,k in links))
        return select_pilot(ids, kin, 5, 177)
    selected, counts = cohort(edges)
    assert (selected, counts) == cohort([(j,i,k) for i,j,k in reversed(edges)])
    assert 2 <= len(selected) <= 5
    for group in [set("123"), set("45"), set("67")]:
        assert not selected.intersection(group) or group.issubset(selected)
    assert counts["candidate_components"] == 3 and counts["isolated_candidates"] == 2
    all_supported, _ = select_pilot(ids, kin, 10, 177)
    assert all_supported == set("1234567")
    with pytest.raises(ValueError, match="component fits"):
        select_pilot(set("123"), kin, 2, 177)


@pytest.mark.parametrize("map_arg", ["default", "autosomes.map", "my maps/chr@.txt"])
@pytest.mark.parametrize("pilot, command", [("0", "snp-grm"), ("1", "snp-rhe")])
def test_wgs_driver_passes_one_shared_map(tmp_path, map_arg, pilot, command):
    driver = Path(__file__).resolve().parents[1] / "examples/rdr_aou/wgs_ldms.sh"
    for name in ("design.sqlite", "diploid.npz", "origins", "panel.vcf", "maf_ld", "pheno", "autosomes.map"):
        (tmp_path / name).write_text("fixture\n")
    (tmp_path / "vcfs").write_text("panel.vcf\n")
    capture = tmp_path / "record-args"
    capture.write_text('#!/bin/sh\nprintf "%s\\n" "$@" > "$1.args"\n')
    capture.chmod(0o755)
    env = dict(PATH=os.environ["PATH"], SNIPAR_RDR=str(capture), WGS_ORIGINS="origins", RHE_PILOT_ONLY=pilot)
    subprocess.run(["bash", driver, ".", ".", "vcfs", "maf_ld", map_arg, "out", "pheno", "height"],
                   check=True, cwd=tmp_path, env=env)
    args = (tmp_path / f"{command}.args").read_text().splitlines()
    if map_arg == "default":
        assert "--map" not in args
    else:
        assert args.count("--map") == 1
        assert args[args.index("--map") + 1] == map_arg
