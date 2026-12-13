"""Crossover maps for phased parental-origin and sibling IBD inference.

The bundled curves integrate the 1-Mb paternal and maternal crossover
rates of Halldorsson et al. (2019) on GRCh38. See tools/prepare_decode_crossovers.py.
The common map still defines the output scale and the LD window.
"""
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np

from .map import read_map_anchors, _linear_endpoints

ROLES = ("paternal", "maternal")
TABLE = Path(__file__).with_name("util_data") / "decode_map" / "crossovers.tsv"


def add_options(parser):
    parser.add_argument("--genome-build", choices=("GRCh37", "GRCh38"),
                        help="Use the correct build for all maps. Bundled maps assume GRCh38.")
    parser.add_argument("--sex-averaged", action="store_true",
                        help="Use the common reporting map for both transmissions. By default "
                             "phased GRCh38 uses the bundled paternal and maternal deCODE rates.")
    for role in ROLES:
        parser.add_argument("--" + role + "-map", type=Path, metavar="FILE",
                            help=f"Custom {role} crossover map. Supply both cumulative cM curves "
                                 "with pposition and gposition columns. @ is replaced by the chromosome.")


def requested(args):
    return any(getattr(args, name, None) for name in ("paternal_map", "maternal_map", "sex_averaged"))


def from_args(args):
    """None selects by build, an empty tuple requests the historical common map."""
    paths = tuple(getattr(args, k + "_map", None) for k in ROLES)
    if getattr(args, "sex_averaged", False):
        if any(paths):
            raise ValueError("Choose --sex-averaged or a custom pair of paternal and maternal maps")
        return ()
    if any(paths):
        if not all(paths):
            raise ValueError("Supply --paternal-map and --maternal-map together")
        return tuple(Path(x).expanduser() for x in paths)
    return None


def chromosome_paths(paths, chrom):
    number = str(chrom).removeprefix("chr")
    return tuple(Path(str(p).replace("@", number)) for p in paths)


@lru_cache(maxsize=1)
def _table():
    raw = np.loadtxt(TABLE, skiprows=1)
    raw.flags.writeable = False
    return raw


@lru_cache(maxsize=22)
def bundled(chrom):
    """Return the chromosome's common anchors and both cumulative curves."""
    number = str(chrom).removeprefix("chr")
    if not number.isdigit() or not 1 <= int(number) <= 22:
        raise ValueError("The bundled paternal and maternal maps cover GRCh38 autosomes 1–22.")
    data = _table()
    rows = data[data[:, 0] == int(number), 1:]
    rows.flags.writeable = False
    return ((rows[:, 0], rows[:, 1]), (rows[:, 0], rows[:, 2]))


def resolve(chrom, paths=None, build=None):
    """Choose a pair of maps once per chromosome, before either marker filter."""
    if paths:
        anchors = []
        for filename in chromosome_paths(paths, chrom):
            x, y = read_map_anchors(filename)
            if len(x) < 2 or y[-1] == y[0]:
                raise ValueError(f"Expected a nonconstant chromosome crossover map in {filename}")
            anchors.append((x, y))
        print("Using supplied paternal and maternal maps for phased inference.")
        return tuple(anchors)
    if paths == ():
        print("Using the common map for both paternal and maternal transmissions.")
        return None
    number = str(chrom).removeprefix("chr")
    if build == "GRCh37" or not number.isdigit() or not 1 <= int(number) <= 22:
        print("Using the common map for both parental transmissions outside GRCh38 autosomes. "
              "Supply --paternal-map and --maternal-map for sex-specific inference.", file=sys.stderr)
        return None
    print("Using bundled deCODE paternal and maternal crossover maps (GRCh38, 1 Mb). "
          "Check the genome build and father/mother columns. Reported lengths use the common map.",
          file=sys.stderr)
    return bundled(chrom)


def coordinates(positions, anchors):
    """Interpolate on the same pair of curves before and after marker filtering."""
    if anchors is None:
        return None
    result = np.empty((2, len(positions)), dtype=np.float64)
    for row, (bp, cm) in zip(result, anchors):
        row[:] = np.interp(positions, bp, cm)
        _linear_endpoints(positions, row, bp, cm)
        if not np.isfinite(row).all() or np.any(np.diff(row) < 0):
            raise ValueError("Invalid crossover map or unordered markers")
    return result
