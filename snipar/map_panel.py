"""Export SNIPar's bundled common map or either parental crossover map."""
import argparse
from pathlib import Path
import sys

import numpy as np

CHROMS = tuple(range(1, 23))


def intervals(chrom):
    """Load the bundled sex-averaged deCODE intervals for one autosome."""
    c = str(chrom).removeprefix("chr").lstrip("0")
    if not c.isdigit() or int(c) not in CHROMS:
        raise ValueError(
            "The bundled GRCh38 map covers chromosomes 1–22. Supply --map for this chromosome."
        )
    path = Path(__file__).parent / "util_data" / "decode_map" / f"chr_{c}.gz"
    return np.loadtxt(path, skiprows=1)


def reference(chrom):
    """Return the bundled sex-averaged deCODE anchors for an autosome."""
    rows = intervals(chrom)
    return np.r_[rows[:, 0], rows[-1, 1]].astype(np.int64), np.r_[rows[:, 2], rows[-1, 2]]


def warn_default():
    print(
        "WARNING: Using the bundled sex-averaged deCODE map. This assumes GRCh38 coordinates. "
        "Supply a matching map for other builds.",
        file=sys.stderr,
        flush=True,
    )


def export_reference(chrom, out, fmt="plink", *, warn=True, sex="average"):
    """Export one cumulative map for programs requiring a map file."""
    if sex == "average":
        if warn:
            warn_default()
        bp, cm = reference(chrom)
    else:
        from snipar.sex_maps import ROLES, bundled
        bp, cm = bundled(chrom)[ROLES.index(sex)]
    if fmt == "plink":
        with open(out, "x") as f:
            for x, y in zip(bp, cm):
                f.write(f"{chrom}\t{chrom}:{int(x)}\t{y:.15g}\t{int(x)}\n")
    elif fmt == "snipar":
        with open(out, "x") as f:
            np.savetxt(
                f,
                np.column_stack((bp, cm)),
                header="pposition\tgposition",
                comments="",
                fmt=["%d", "%.15g"],
                delimiter="\t",
            )
    else:
        raise ValueError("Expected plink or snipar map format")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    export = commands.add_parser("export", help="Write one bundled GRCh38 genetic map")
    export.add_argument("--chrom", required=True, help="Autosome, e.g. 1 or chr1")
    export.add_argument("--sex", choices=["average", "paternal", "maternal"], default="average",
                        help="Common reporting map or one of the two 1-Mb crossover maps")
    export.add_argument("--format", choices=["plink", "snipar"], default="plink")
    export.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    export_reference(args.chrom, args.out, args.format, sex=args.sex)


if __name__ == "__main__":
    main()
