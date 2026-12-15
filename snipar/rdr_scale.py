"""Cross-fit trait means and variances on whole pedigrees for local GRDR.

Use the same raw inputs as 'snipar-rdr screen'. The screen supplies the mean
covariates and eligibility rules. A subset of the covariates, usually ancestry
PCs, predicts the residual variance. For 0/1 traits the fitted case probability
determines both moments. The adjusted phenotype table must stay at the site.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.special import expit

from . import rdr_inputs, rdr_screen
from .rdr_power.cli import jackknife_groups


def fit_log_variance(x, square):
    """Fit a log link by Fisher scoring on squared training residuals."""
    start = np.mean(square)
    if not np.isfinite(start) or start <= 0:
        raise ValueError("The training phenotype has zero or nonfinite residual variance")
    q, r = np.linalg.qr(x, mode="reduced")
    if np.linalg.matrix_rank(r) != x.shape[1]:
        raise ValueError("The variance covariates are rank deficient in a training fold")
    coefficients = np.zeros(x.shape[1])
    coefficients[0] = np.log(start)
    for _ in range(100):
        relative = square * np.exp(-(x @ coefficients))
        step = np.linalg.solve(r, q.T @ (relative - 1))
        change = np.max(np.abs(x @ step))
        coefficients += step / max(1, change / 0.7)
        if change < 1e-7:
            return coefficients
    raise ValueError("The log-variance regression did not converge in a training fold")


def fit_logit(x, y):
    """Fit the training sample's mean. Do not clip probabilities or use test outcomes."""
    rate = float(np.mean(y))
    if not 0 < rate < 1:
        raise ValueError("A training fold needs both cases and controls")
    # Work in the training QR basis. This also handles e.g. age and age squared.
    q, r = np.linalg.qr(x, mode="reduced")
    if np.linalg.matrix_rank(r) < x.shape[1]:
        raise ValueError("The binary mean covariates are rank deficient in a training fold")
    b = np.zeros(x.shape[1])
    b[0] = np.log(rate / (1.0 - rate))
    v = r @ b
    for _ in range(100):
        eta = q @ v
        p = expit(eta)
        fisher = q.T @ ((p * expit(-eta))[:, None] * q)
        if np.linalg.matrix_rank(fisher) < len(v):
            break
        step = np.linalg.solve(fisher, q.T @ (y - p))
        change = np.max(np.abs(q @ step))
        v += step / max(1.0, change / 2.0)
        if change < 1e-8:
            # A separating column can give an apparently tiny score when
            # fitted risks have already reached zero or one.
            if np.all((2 * y - 1) * eta > 0):
                break
            return np.linalg.solve(r, v)
    raise ValueError("Logistic regression failed in a training fold. Check separation and sparse strata")


def adjust(y, location, scale, folds, *, binary=False):
    """Return held-out residuals and SDs. Designs have an intercept in column 0."""
    y = np.asarray(y, float)
    folds = np.asarray(folds)
    if binary and not np.isin(y, (0.0, 1.0)).all():
        raise ValueError("Binary traits must be coded 0 and 1")
    if np.unique(folds).size < 3:
        raise ValueError("Fewer than three measured pedigree folds")
    centered = np.empty_like(y)
    sd = np.empty_like(y)
    for fold in np.unique(folds):
        train = folds != fold
        x = location[train]
        if binary:
            log_odds = location[~train] @ fit_logit(x, y[train])
            p = expit(log_odds)
            if np.any((p <= 0) | (p >= 1)):
                raise ValueError("Held-out fitted risks reached zero or one. Check extrapolation")
            centered[~train] = y[~train] - p
            sd[~train] = np.sqrt(p * expit(-log_odds))
        else:
            b, _, rank, _ = np.linalg.lstsq(x, y[train], rcond=None)
            df = len(x) - rank
            if rank != x.shape[1] or df <= 0:
                raise ValueError("Mean design is rank deficient or has no residual degrees of freedom")
            residual = y[train] - x @ b
            if np.linalg.norm(residual) <= 1e-12 * np.linalg.norm(y[train]):
                raise ValueError("No residual variation after the training mean fit")
            a = fit_log_variance(scale[train], residual**2 * (len(x) / df))
            centered[~train] = y[~train] - location[~train] @ b
            sd[~train] = np.exp((scale[~train] @ a) / 2)
    if not (np.isfinite(centered).all() and np.isfinite(sd).all() and (sd > 0).all()):
        raise ValueError("A held-out fold has an invalid predicted mean or SD")
    return centered, sd


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(1024 * 1024), b""):
            sha.update(buf)
    return sha.hexdigest()


def fit_column(y, location, scale, folds, binary, name, center_only):
    """Fit one trait, keeping one fixed fold membership across all outcomes."""
    ok = np.isfinite(y)
    values = y[ok]
    centered, sd = adjust(values, location[ok], scale[ok], folds[ok], binary=binary)
    z = centered / sd
    if not np.isfinite(z).all() or len(np.unique(z)) < 2:
        raise ValueError("No finite variation in standardized phenotype")
    d = dict(
        trait=name,
        model="logistic" if binary else "linear_log_variance",
        n=len(values),
        cases=int(values.sum()) if binary else None,
        controls=int(len(values) - values.sum()) if binary else None,
        folds=len(np.unique(folds[ok])),
        min_risk=float(np.min(values - centered)) if binary else None,
        max_risk=float(np.max(values - centered)) if binary else None,
        min_sd=float(np.min(sd)),
        median_sd=float(np.median(sd)),
        max_sd=float(np.max(sd)),
        mean_z=float(np.mean(z)),
        mean_z_squared=float(np.mean(z * z)),
        max_absolute_z=float(np.max(np.abs(z))),
    )
    # The same column is reused in every pair intersection.
    y[ok] = centered if center_only else z
    return d


def standardize(args, stage, tmp):
    inventory = json.loads((args.screen / "screen.json").read_text())
    if "input_sha256" in inventory and inventory["input_sha256"] != rdr_screen.input_digests(args):
        raise ValueError("Inputs have changed. Re-run screen on the current files")
    eligible = (args.screen / "eligible_traits.txt").read_text().splitlines()
    if len(eligible) != inventory["eligible"] or len(set(eligible)) != len(eligible):
        raise ValueError("Use the unmodified screen directory")
    names = args.traits.read_text().splitlines() if args.traits else eligible
    if not names or len(set(names)) != len(names) or set(names) - set(eligible):
        raise ValueError("Select distinct traits from eligible_traits.txt")
    fixed = inventory["covariates"]
    if len(set(args.pcs)) != len(args.pcs) or not set(args.pcs) <= set(fixed):
        raise ValueError("Include the supplied PC columns once in the original screen covariates")
    roster = rdr_screen.family_roster(args)
    n = len(roster.ids)
    if n != inventory["all_genotyped_offspring"] or len(roster.samples) != inventory["genotyped_people"]:
        raise ValueError("Pedigree or genotyped roster differs from the screen")
    if roster.dependency_block_conflicts:
        raise ValueError("Assign linked families the same block_id before fitting")
    groups = jackknife_groups(roster.block, args.folds)
    if groups is None:
        raise ValueError("At least three pedigree blocks and folds are required")

    # One pass over the original table. Large local panels spill to the
    # private temporary directory. Each fit then needs only one column.
    shape = (n, len(names))
    if 8 * n * len(names) > 64 * 1024**2:
        values = np.memmap(tmp / "work", dtype="f8", mode="w+", shape=shape)
    else:
        values = np.empty(shape, dtype=float)
    values[:] = np.nan
    location = np.ones((n, len(fixed) + 1))
    location[:, 1:] = np.nan

    def receive(pos, x, y):
        location[pos, 1:] = x
        values[pos, :] = y

    read = argparse.Namespace(traits=names, covariates=fixed, phenotypes=args.phenotypes, no_pairs=True, **rdr_inputs.sample_options(args))
    with (args.screen / "traits.tsv").open(newline="") as f:
        reference = {r["trait"]: r for r in csv.DictReader(f, delimiter="\t")}
    _, _, varies, binary, cases, _, ambiguous = rdr_screen._read(read, roster.ids, on_row=receive)
    scale = location[:, [0, *[fixed.index(v) + 1 for v in args.pcs]]]
    diagnostics = []
    for j, name in enumerate(names):
        r = reference[name]
        if (
            r["status"] != "eligible"
            or int(r["n"]) != np.isfinite(values[:, j]).sum()
            or r["cases"] != (str(cases[j]) if binary[j] else "")
            or not varies[j]
        ):
            raise ValueError(f"{name}: phenotype counts or coding differ from the screen")
        if ambiguous[j]:
            raise ValueError(f"{name}: recode the two observed levels as control 0 and case 1")
        try:
            with np.errstate(over="raise", invalid="raise", divide="raise"):
                detail = fit_column(
                    values[:, j], location, scale, groups, bool(binary[j]), name, args.center_only
                )
            diagnostics.append(detail)
        except (ValueError, FloatingPointError, np.linalg.LinAlgError) as exc:
            raise ValueError(f"{name}: {exc}") from exc

    output = stage / "phenotypes.tsv"
    with output.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["id", *names])
        for k, values_i in zip(roster.ids, values):
            w.writerow([k, *("NA" if np.isnan(v) else str(v) for v in values_i)])
    del values
    with (stage / "diagnostics.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(diagnostics[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(diagnostics)
    report = dict(
        version=1,
        traits=names,
        binary_traits=[name for k, name in enumerate(names) if binary[k]],
        mean_covariates=fixed,
        scale_covariates=args.pcs,
        folds=int(len(np.unique(groups))),
        unit="pedigree block",
        quantitative="linear mean, log residual variance",
        binary="logistic mean, Bernoulli variance",
        scale="mean_adjusted" if args.center_only else "mean_sd_adjusted",
        phenotype_sha256=digest(output),
        screen_sha256={
            name: digest(args.screen / name)
            for name in ("screen.json", "eligible_traits.txt", "traits.tsv", "pairs.tsv")
            if (args.screen / name).is_file()
        },
    )
    (stage / "adjustment.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def main(argv=None):
    p = argparse.ArgumentParser(prog="snipar-rdr standardize", description=__doc__)
    p.add_argument("--phenotypes", "--phenofile", required=True, type=Path)
    for field in ("pedigree", "genotyped", "screen", "out"):
        p.add_argument("--" + field, type=Path, required=True)
    p.add_argument("--traits", type=Path, help="Optional subset of eligible traits, one per line")
    p.add_argument(
        "--pcs", nargs="+", required=True, help="Ancestry columns among the original screen covariates"
    )
    p.add_argument("--folds", type=int, default=5, help="Held-out pedigree groups (default 5)")
    p.add_argument(
        "--center-only",
        action="store_true",
        help="Save held-out mean residuals without dividing by their predicted SD",
    )
    rdr_inputs.add_sample_options(p)
    args = p.parse_args(argv)
    try:
        if args.out.exists():
            raise ValueError("Choose a new --out directory")
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=args.out.parent) as name:
            tmp = Path(name)
            stage = tmp / "adjusted"
            stage.mkdir(mode=0o700)
            report = standardize(args, stage, tmp)
            stage.rename(args.out)
        print(
            f"Adjusted {len(report['traits'])} traits in {report['folds']} folds. "
            "Review diagnostics.tsv. Keep all outputs local."
        )
    except (OSError, KeyError, ValueError, csv.Error) as exc:
        p.error(str(exc))
