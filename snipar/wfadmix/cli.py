"""Ancestry and PC transmission options for pgs.py."""
import argparse
from importlib import import_module
from pathlib import Path


# Keep specialised readers and phasing code out of ordinary PGS analyses.
_COMMANDS = {
    "score": "Combine local ancestry and parental origin to write scores.tsv",
    "pc": "Project fixed PC loadings onto offspring, parents and transmitted copies",
    "fit": "Estimate within-family effects from scores.tsv, optionally with --grm",
    "pgs-export": "Export a two-source contrast for pgs.py --robust",
    "phase": "Orient offspring haplotypes using the observed pedigree",
    "lai": "Convert local ancestry calls from FLARE or Gnomix",
    "learn": "Fit ancestry components or project phased genomes",
    "learn-panel": "Build a candidate reference panel from discovery genomes",
    "workbench": "Prepare pedigrees and phased VCFs for batch analysis",
    "grm": "Fit with a sparse relationship matrix (equivalent to fit --grm FILE)",
}


def _score(argv):
    from .native import add_relationships, relationship_rows
    from .origin import score

    parser = argparse.ArgumentParser(
        prog="pgs.py --transmission score",
        description="Score ancestry fractions and parental transmissions on a common marker grid.")
    add_relationships(parser, legacy=True)
    parser.add_argument("--vcf", required=True, help="Phased VCF with the same copy order as the calls")
    parser.add_argument("--calls", required=True, help="Local ancestry calls for each haplotype")
    parser.add_argument("--map", required=True, help="Tab-separated chrom, pos and cm columns")
    phase = parser.add_mutually_exclusive_group()
    phase.add_argument("--phase-dir", help="Saved phase evidence for the oriented VCF")
    phase.add_argument("--joint", help="SNIPar joint HDF5 pattern with @ for chromosome")
    parser.add_argument("--sources", nargs="+", required=True, help="Ancestry labels in call order")
    parser.add_argument("--weighting", choices=("bp", "cm"), default="bp")
    parser.add_argument("--min-confidence", type=float, default=0.)
    parser.add_argument("--min-posterior", type=float, default=.9)
    parser.add_argument("--min-coverage", type=float, default=.95)
    parser.add_argument("--switch-rate", type=float, default=.05, help="Switches per Morgan")
    parser.add_argument("--out", type=Path, required=True, help="Directory for scores.tsv and QC files")
    args = parser.parse_args(argv)
    families = relationship_rows(args, args.vcf)
    score(families, args.vcf, args.calls, args.map, args.sources, args.out,
          weighting=args.weighting, min_confidence=args.min_confidence,
          min_posterior=args.min_posterior, min_coverage=args.min_coverage,
          switch_rate=args.switch_rate, joint=args.joint, phase_dir=args.phase_dir)


def transmission(argv):
    """Dispatch only analysis commands. Research experiments live in examples/wfadmix."""
    if not argv or argv[0] not in _COMMANDS:
        parser = argparse.ArgumentParser(
            prog="pgs.py --transmission",
            description="Score inherited ancestry or PCs and analyse quantitative traits.",
            epilog="Run pgs.py --transmission COMMAND --help for inputs and outputs.")
        sub = parser.add_subparsers(dest="command", required=True, metavar="COMMAND")
        for name, description in _COMMANDS.items():
            sub.add_parser(name, help=description)
        parser.parse_args(argv)
    command, rest = argv[0], argv[1:]
    if command == "score":
        return _score(rest)
    if command in ("fit", "grm"):
        from .grm import main
        return main(rest, require_grm=command == "grm")
    module = {"pgs-export": "pgs_bridge", "learn-panel": "panel"}.get(command, command)
    return import_module("." + module, __package__).main(rest)
