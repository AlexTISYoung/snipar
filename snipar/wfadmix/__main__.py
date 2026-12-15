"""Command-line entry points for transmission analysis."""
import argparse
import json
import sys
from importlib import import_module
from pathlib import Path


def _json(path, obj):
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n")


def main(argv=None):
    args = list(sys.argv[1:] if argv is None else argv)
    helpers = {"workbench": "Prepare pedigrees and phased VCFs or generate a synthetic demo",
               "chromosome": "Simulate and audit admixed families on 1000 Genomes chromosome 22",
               "equilibrium": "Simulate repeated ancestry and phenotype assortment",
               "pgs-export": "Write two-source scores for the native pgs.py robust estimator",
               "learn-panel": "Build a candidate donor panel from anonymous discovery genomes",
               "learn": "Fit unlabeled ancestry components and project phased genomes",
               "phase": "Orient child haplotypes by observed pedigree transmissions",
               "grm": "Fit family contrasts with a sparse relationship matrix",
               "lai": "Convert FLARE or Gnomix output and check haplotype order",
               "pc": "Project fixed loadings and fit PC regressions",
               "validate": "Audit orientation accuracy on the synthetic demo"}
    if args and args[0] == "fit" and any(a == "--grm" or a.startswith("--grm=") for a in args[1:]):
        args[0] = "grm"
    if args and args[0] in helpers:
        import_module("." + {"pgs-export": "pgs_bridge", "learn-panel": "panel"}.get(args[0], args[0]), __package__).main(args[1:])
        return
    parser = argparse.ArgumentParser(prog="admix.py" if Path(sys.argv[0]).name == "admix.py" else "snipar-admix", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name, help_text in helpers.items():
        sub.add_parser(name, help=help_text)
    score = sub.add_parser("score", help="Infer origins and integrate ancestry calls")
    from .native import (add_outcomes, add_relationships, analysis_inputs, describe_outcome,
                         relationship_rows)
    add_relationships(score, legacy=True)
    for name in ("calls", "vcf"):
        score.add_argument("--"+name, required=True)
    score.add_argument("--map", required=True, dest="map_path")
    alignment = score.add_mutually_exclusive_group()
    alignment.add_argument("--phase-dir", help="Use saved phase evidence for the oriented VCF")
    alignment.add_argument("--joint", help="Native SNIPar joint HDF5 pattern with @ for chromosome")
    score.add_argument("--sources", nargs="+", required=True)
    score.add_argument("--weighting", choices=("bp", "cm"), default="bp")
    score.add_argument("--min-confidence", type=float, default=0.)
    score.add_argument("--min-posterior", type=float, default=.9)
    score.add_argument("--min-coverage", type=float, default=.95)
    score.add_argument("--switch-rate", type=float, default=.05, help="switches per Morgan")
    fit = sub.add_parser("fit", help="Fit transmission models to a score table")
    add_outcomes(fit)
    fit.add_argument("--scores", required=True, dest="path")
    fit.add_argument("--grm", help="Use the sparse GLS fit. See grm --help for additional options.")
    fit.add_argument("--axes", nargs="+", required=True)
    fit.add_argument("--baseline", help="Omitted ancestry. Leave out only for PC scores.")
    fit.add_argument("--covariates", nargs="+", default=[])
    sim = sub.add_parser("simulate", help="Run synthetic repeated-meiosis experiments")
    sim.add_argument("--families", type=int, default=700)
    sim.add_argument("--reps", type=int, default=250)
    sim.add_argument("--seed", type=int, default=7431)
    sim.add_argument("--scenarios", nargs="+")
    mcps = sub.add_parser("mcps", help="Audit published MCPS summary estimates and power")
    mcps.add_argument("--workbook", dest="path",
                      default="references/mcps/41586_2026_11039_MOESM3_ESM.xlsx")
    for p in (score, fit, sim, mcps):
        p.add_argument("--out", required=True)
    parsed = parser.parse_args(argv)
    args = vars(parsed).copy()
    command = args.pop("command")
    if command == "score":
        from .origin import score as process
        families = relationship_rows(parsed, parsed.vcf)
        for key in ("pedigree", "king", "agesex", "imp", "keep", "families", "pedigree_nan"):
            args.pop(key)
        process(families=families, **args)
    elif command == "fit":
        from .estimate import fit_file
        dest = args.pop("out")
        scores, covariates, meta = analysis_inputs(parsed, parsed.path)
        result = describe_outcome(fit_file(scores, parsed.axes, parsed.baseline, covariates), meta)
        _json(dest, result)
        if result["models"]["pooled"]["status"] != "ok":
            parser.error("Pooled fit unavailable. Inspect " + dest)
    elif command == "simulate":
        from .simulate import run
        run(**args)
    else:
        from .benchmark import benchmark
        _json(args["out"], benchmark(args["path"]))


if __name__ == "__main__":
    main()
