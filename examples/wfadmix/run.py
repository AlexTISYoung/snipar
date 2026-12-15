"""Run simulations and benchmarks for the SNIPar transmission estimators."""

import argparse
from importlib import import_module
import json
from pathlib import Path
import sys


def _experiment(name):
    # Support both "python run.py" here and "python -m examples.wfadmix.run".
    package = f"{__package__}.experiments" if __package__ else "experiments"
    return import_module("." + name, package)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    parser = argparse.ArgumentParser(
        description=__doc__, epilog="For cohort analyses, see pgs.py --transmission --help.")
    commands = parser.add_subparsers(dest="command", required=True)
    # These larger experiments each define their own arguments and stages.
    for name, help_text in (
        ("chromosome", "Simulate and audit transmission on chromosome 22"),
        ("equilibrium", "Simulate repeated ancestry and phenotype assortment"),
        ("validate", "Check inferred parental origin against the Workbench simulation"),
    ):
        sub = commands.add_parser(name, help=help_text)
        if argv and argv[0] == name:
            return _experiment(name).main(argv[1:], prog=sub.prog)

    sim = commands.add_parser("simulate", help="Repeat meioses in simulated families")
    sim.add_argument("--families", type=int, default=700)
    sim.add_argument("--reps", type=int, default=250)
    sim.add_argument("--seed", type=int, default=7431)
    sim.add_argument("--scenarios", nargs="+")
    sim.add_argument("--out", type=Path, required=True)

    compare = commands.add_parser("compare-pgs", help="Compare transmitted PCs with ordinary PGS scoring")
    compare.add_argument("--projection", type=Path, required=True, help="Output of pgs.py --transmission pc")
    compare.add_argument("--vcf", type=Path, required=True, help="Same phased VCF used to project the PC")
    compare.add_argument("--map", dest="mapfile", type=Path, required=True, help="PGS map pattern with @ for chromosome")
    compare.add_argument("--checkout", type=Path, help="Optional historical SNIPar checkout for the pinned replay")
    compare.add_argument("--out", type=Path, required=True, help="Directory for comparison.json and PGS output")

    mcps = commands.add_parser("mcps", help="Read published MCPS summaries and check power")
    mcps.add_argument("--workbook", type=Path,
                      default="references/mcps/41586_2026_11039_MOESM3_ESM.xlsx")
    mcps.add_argument("--out", type=Path, required=True)

    learn = commands.add_parser("learn", help="Evaluate ancestry inference on synthetic data")
    stages = learn.add_subparsers(dest="stage", required=True)
    for step, label in (("simulate", "Generate discovery and family VCFs"),
                        ("demo", "Run the complete synthetic example and audit"),
                        ("audit", "Evaluate an existing run against held-out truth")):
        stage = stages.add_parser(step, help=label)
        stage.add_argument("--out", required=True, type=Path)
        if step == "demo":
            stage.add_argument("--k", type=int, nargs="+", default=[2, 3, 4])
        if step != "audit":
            stage.add_argument("--seed", type=int, default=817)
            stage.add_argument("--families", type=int, default=120)

    work = commands.add_parser("workbench", help="Generate and check Workbench fixtures")
    steps = work.add_subparsers(dest="step", required=True)
    demo = steps.add_parser("demo", help="Prepare example families, genotypes and known ancestry")
    demo.add_argument("--out", type=Path, required=True)
    pipeline = steps.add_parser("pipeline", help="Test the family-batched driver")
    stages = pipeline.add_subparsers(dest="stage", required=True)
    for name, label in (("demo", "Generate training and query samples with phase switches"),
                        ("audit-demo", "Compare called transmissions with truth after fitting")):
        stage = stages.add_parser(name, help=label)
        stage.add_argument("--out", type=Path, required=True)

    args = vars(parser.parse_args(argv))
    command = args.pop("command")
    if command == "simulate":
        _experiment("simulate").run(**args)
    elif command == "compare-pgs":
        _experiment("compare_pgs").compare(**args)
    elif command == "mcps":
        data = _experiment("benchmark").benchmark(args["workbook"])
        args["out"].parent.mkdir(exist_ok=True, parents=True)
        args["out"].write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    elif command == "learn":
        getattr(_experiment("learn_demo"), args.pop("stage"))(**args)
    elif command == "workbench":
        workbench = _experiment("workbench_demo")
        out = args["out"]
        if args["step"] == "demo":
            from snipar.wfadmix.workbench import prepare
            workbench.generate(out)
            prepare(out, out / "prepared")
        elif args["stage"] == "demo":
            workbench.demo(out)
        else:
            workbench.audit_demo(out)


if __name__ == "__main__":
    main()
