"""All of Us pilot selection and WGS driver inputs."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

EXAMPLES = Path(__file__).resolve().parents[1] / "examples/rdr_aou"
sys.path.insert(0, str(EXAMPLES))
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
@pytest.mark.parametrize("ld_options", [
    {}, {"LD_SAMPLE_SIZE": "1500", "LD_SEED": "0", "LD_CACHE_DIR": "scratch space"},
    {"LD_CACHE": "0"},
])
def test_wgs_driver_passes_one_shared_map(tmp_path, map_arg, pilot, command, ld_options):
    driver = EXAMPLES / "wgs_ldms.sh"
    (tmp_path / "scratch space").mkdir()
    for name in ("design.sqlite", "diploid.npz", "origins", "panel.vcf", "pheno", "autosomes.map"):
        (tmp_path / name).write_text("fixture\n")
    (tmp_path / "vcfs").write_text("panel.vcf\n")
    capture = tmp_path / "record-args"
    capture.write_text('#!/bin/sh\nprintf "%s\\n" "$@" > "$1.args"\n')
    capture.chmod(0o755)
    env = dict(PATH=os.environ["PATH"], SNIPAR_RDR=str(capture), WGS_ORIGINS="origins",
               RHE_PILOT_ONLY=pilot, **ld_options)
    subprocess.run(["bash", driver, ".", ".", "vcfs", map_arg, "out", "pheno", "height"],
                   check=True, cwd=tmp_path, env=env)
    args = (tmp_path / f"{command}.args").read_text().splitlines()
    check_study_ld(args, ld_options)
    if map_arg == "default":
        assert "--map" not in args
    else:
        assert args.count("--map") == 1
        assert args[args.index("--map") + 1] == map_arg


def check_study_ld(args, options):
    assert "--maf-ld" not in args and "--reference-weights" not in args
    assert "--duo-het-below" not in args and "--transmission-qc" in args
    assert "--family-ld" not in args
    assert ("--no-ld-cache" in args) == (options.get("LD_CACHE") == "0")
    assert ("--ld-cache-dir" in args) == ("LD_CACHE_DIR" in options)
    if "LD_CACHE_DIR" in options:
        assert args[args.index("--ld-cache-dir")+1] == options["LD_CACHE_DIR"]
    start = args.index("--study-ld")
    assert args[start + 1:start + 13] == [
        "--ld-sample-size", options.get("LD_SAMPLE_SIZE", "20000"), "--ld-seed", options.get("LD_SEED", "87131"),
        "--maf-breaks", ".001", ".01", ".10", "--min-maf", "0.0001", "--min-call-rate", ".99"
    ]


@pytest.mark.parametrize("ld_options", [{}, {"LD_SAMPLE_SIZE": "2000", "LD_SEED": "900", "LD_CACHE_DIR": "."}])
def test_one_chromosome_derives_bins_from_selected_vcf(tmp_path, ld_options):
    # Stub rejoining and snipar-rdr to exercise the shell scripts together.
    (tmp_path / "inputs").mkdir()
    (tmp_path / "inputs/manifest.tsv").write_text(
        "chrom\tvcf\tmap\nchr1\tfirst\tunused.map\nchr22\tlast\tchr22.map\n"
    )
    scaffold = tmp_path / "shards/chr22/chr22.family.vcf.gz"
    scaffold.parent.mkdir(parents=True)
    for name in ("pheno", "panel.vcf", "chr22.map", "families.tsv", "genotyped.tsv", scaffold):
        (tmp_path / name).write_text("fixture\n")
    join = tmp_path / "stub-join"
    join.write_text('#!/bin/sh\nmkdir out/joined\necho fixture > out/joined/origins.tsv\n')
    join.chmod(0o755)
    capture = tmp_path / "capture"
    capture.write_text(
        '#!/bin/sh\nprintf "%s\\n" "$@" > "$1.args"\n'
        'if [ "$1" = design ]; then echo fixture > out/matched/design.sqlite; fi\n'
    )
    capture.chmod(0o755)
    env = dict(PATH=os.environ["PATH"], SNIPAR_RDR=str(capture), PYTHON=str(join),
               PHASE_SCAFFOLD_LIST="select-from-saved-run", VARIANCE_COVARIATES="pc1 pc2", **ld_options)
    subprocess.run(["bash", EXAMPLES / "wgs_chromosome_pilot.sh", ".", "chr22", "2", "panel.vcf",
                    "out", "pheno", "height", "age", "pc1", "pc2"], check=True, cwd=tmp_path, env=env)
    args = (tmp_path / "snp-grm.args").read_text().splitlines()
    check_study_ld(args, ld_options)
    assert args[args.index("--vcf") + 1] == "panel.vcf"
    assert args[args.index("--phase-vcf") + 1] == str(scaffold.resolve())
    assert args[args.index("--map") + 1] == "chr22.map"
    assert args[args.index("--origins") + 1] == "out/joined/origins.tsv"
    assert args[args.index("--mask") + 1] == "out/joined/mask.tsv"
    fit = (tmp_path / "snp-fit.args").read_text().splitlines()
    assert fit[fit.index("--pheno") + 1:fit.index("--design")] == ["height", "--covariates", "age", "pc1", "pc2"]
    assert fit[fit.index("--variance-covariates") + 1:][:2] == ["pc1", "pc2"]


@pytest.mark.parametrize("driver", ["wgs_ldms.sh", "wgs_chromosome_pilot.sh"])
@pytest.mark.parametrize("setting", ["WGS_REFERENCE_WEIGHTS", "DUO_HET_BELOW", None])
def test_wgs_rejects_obsolete_inputs_before_build(tmp_path, driver, setting):
    args = [".", "chr22", "2", "panel.vcf", "out", "pheno", "height"]
    env = {"PATH": os.environ["PATH"]}
    if setting is not None:
        env[setting] = "0"
    else:
        args.insert(4 if "pilot" in driver else 3, "old_maf_ld.tsv")
    (tmp_path / "pheno").write_text("fixture\n")
    proc = subprocess.run(["bash", EXAMPLES / driver, *args], env=env, cwd=tmp_path,
                          text=True, capture_output=True)
    assert proc.returncode == 2
    assert (setting or "MAF/LD table") in proc.stderr
    assert not (tmp_path / "out").exists()
