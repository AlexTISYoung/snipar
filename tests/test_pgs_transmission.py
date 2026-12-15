"""Check the boundary between ordinary PGS, transmission scoring and examples."""

import pytest

from snipar.scripts import pgs


@pytest.mark.parametrize("prefix", ["transmission", "score", "pc", "fit"])
def test_output_prefix_is_never_a_command(monkeypatch, prefix):
    received = []
    monkeypatch.setattr(pgs, "main", received.append)
    pgs.cli([prefix, "--weights", "weights.txt", "--vcf", "data.vcf", "--robust"])
    args, = received
    assert args.out == prefix and args.robust
    assert args.weights == "weights.txt" and args.vcf == "data.vcf"


@pytest.mark.parametrize("args, flags", [
    ([], ("--weights", "--pgs", "--transmission")),
    (["--transmission"], ("score", "phase", "fit")),
    (["--transmission", "score"], ("--calls", "--sources", "--pedigree")),
    (["--transmission", "fit"], ("--axes", "--scores", "--phenofile")),
])
def test_help_for_each_scoring_mode(args, flags, capsys):
    with pytest.raises(SystemExit) as status:
        pgs.cli([*args, "--help"])
    assert status.value.code == 0
    help_text = capsys.readouterr().out
    for flag in flags:
        assert flag in help_text


def test_pc_scoring_is_not_a_transmission_subcommand():
    with pytest.raises(SystemExit) as status:
        pgs.cli(["--transmission", "pc", "--help"])
    assert status.value.code == 2


@pytest.mark.parametrize("command", ["simulate", "mcps", "chromosome", "equilibrium",
                                      "workbench demo", "learn demo"])
def test_examples_are_excluded_from_the_installed_commands(command):
    with pytest.raises(SystemExit) as status:
        pgs.cli(["--transmission", *command.split(), "--help"])
    assert status.value.code == 2
