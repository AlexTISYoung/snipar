"""Create matched mean-adjusted and mean-and-SD-adjusted phenotypes for GRDR."""
import argparse
import csv
from pathlib import Path

import numpy as np

from snipar.rdr import load_design, phenotypes
from snipar.rdr_power.cli import jackknife_groups


def fit_log_variance(x, square):
    """Fit the log link by Fisher scoring on squared training residuals."""
    start = np.mean(square)
    if start <= 0:
        raise ValueError("The training phenotype has zero residual variance")
    q, r = np.linalg.qr(x, mode="reduced")
    if np.linalg.matrix_rank(r) != x.shape[1]:
        raise ValueError("The variance covariates are rank deficient in a training fold")
    coefficients = np.zeros(x.shape[1])
    coefficients[0] = np.log(start)
    for _ in range(100):
        relative = square*np.exp(-(x@coefficients))
        step = np.linalg.solve(r, q.T@(relative-1))
        change = np.max(np.abs(x@step))
        coefficients += step/max(1, change/.7)
        if change < 1e-7:
            return coefficients
    raise ValueError("The log-variance regression did not converge in a training fold")


def adjust(y, location, scale, folds):
    centered = np.empty_like(y)
    sd = np.empty_like(y)
    for fold in np.unique(folds):
        train = folds != fold
        x = location[train]
        b, _, rank, _ = np.linalg.lstsq(x, y[train], rcond=None)
        df = len(x)-rank
        if rank != x.shape[1] or df <= 0:
            raise ValueError("The mean fit is rank deficient or has no residual degrees of freedom")
        residual = y[train]-x@b
        a = fit_log_variance(scale[train], residual**2*(len(x)/df))
        centered[~train] = y[~train]-location[~train]@b
        sd[~train] = np.exp((scale[~train]@a)/2)
    if not (np.isfinite(sd).all() and (sd > 0).all()):
        raise ValueError("A held-out fold has an invalid predicted standard deviation")
    return centered, sd


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('design', 'phenotypes', 'out'):
        p.add_argument('--'+name, type=Path, required=True)
    p.add_argument('--trait', default='y')
    p.add_argument('--mean-covariates', nargs='+', required=True)
    p.add_argument('--scale-covariates', nargs='+', required=True)
    p.add_argument('--folds', type=int, default=5)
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
    centered, sd = adjust(y, location, scale, fold)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open('w', newline='') as stream:
        rows = csv.writer(stream, delimiter='\t', lineterminator='\n')
        rows.writerow(('id', 'mean_adjusted', 'mean_sd_adjusted', 'predicted_sd', 'fold'))
        rows.writerows(zip(ids, centered, centered/sd, sd, fold, strict=True))


if __name__ == '__main__':
    main()
