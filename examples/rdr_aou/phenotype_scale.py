"""Create matched mean-adjusted and mean-and-SD-adjusted phenotypes for GRDR."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from snipar.rdr import load_design, phenotypes
from snipar.rdr_scale import adjust, digest
from snipar.rdr_power.cli import jackknife_groups


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("design", "phenotypes", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--trait", default="y")
    p.add_argument("--mean-covariates", nargs="+", required=True)
    p.add_argument("--scale-covariates", nargs="+", required=True)
    p.add_argument("--folds", type=int, default=5)
    args = p.parse_args(argv)
    if args.out.resolve() in (args.phenotypes.resolve(), args.design.resolve()):
        p.error("The adjusted phenotype output must be separate from both inputs")
    design = load_design(args.design, memory=False)
    cols = list(dict.fromkeys(args.mean_covariates + args.scale_covariates))
    y, data = phenotypes(design, args.phenotypes, args.trait, cols)
    valid = np.isfinite(y) & np.isfinite(data).all(axis=1)
    ids, y, data = np.asarray(design.ids)[valid], y[valid], data[valid]
    fold = jackknife_groups(np.asarray(design.blocks)[valid], args.folds)
    if fold is None:
        p.error("At least three measured dependency blocks and folds are required")
    location = np.column_stack((np.ones(len(y)), data[:, [cols.index(k) for k in args.mean_covariates]]))
    scale = np.column_stack((np.ones(len(y)), data[:, [cols.index(k) for k in args.scale_covariates]]))
    binary = bool(np.isin(y, (0.0, 1.0)).all())
    manifest = args.out.with_name(args.out.name + ".adjustment.json")
    if manifest.exists() or (binary and args.out.exists()):
        p.error("Choose a fresh --out file for a binary outcome and its adjustment manifest")
    centered, sd = adjust(y, location, scale, fold, binary=binary)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as stream:
        rows = csv.writer(stream, delimiter="\t", lineterminator="\n")
        rows.writerow(("id", "mean_adjusted", "mean_sd_adjusted", "predicted_sd", "fold"))
        rows.writerows(zip(ids, centered, centered / sd, sd, fold, strict=True))
    if binary:
        args.out.chmod(0o600)
        info = dict(
            version=1,
            scale="matched_columns",
            binary_traits=["mean_adjusted", "mean_sd_adjusted"],
            phenotype_sha256=digest(args.out),
        )
        manifest.write_text(json.dumps(info, indent=2) + "\n")
        manifest.chmod(0o600)
        print("Keep the adjustment manifest with this file. Specify one adjusted column per fit.")


if __name__ == "__main__":
    main()
