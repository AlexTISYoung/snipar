"""Check overlapping GWAS contrasts at the chromosome 9 benchmark's prespecified causal SNP."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from compare_observed_robust_chr9 import make_phenotypes
from snipar.imputation.duo_transmit import prepare_duo_transmissions
from snipar.read.bgen import _first_allele_dosage
from snipar.utilities import open_bgen


def family_totals(values, family, n_families):
    sums = np.zeros((n_families, values.shape[1]))
    np.add.at(sums, family, values)
    return sums


def coefficient_weights(design, family, n_families):
    """Independent GLS calculation using the analytic inverse of each sibship block."""
    complete = np.isfinite(design).all(axis=1)
    ids, x = family[complete], design[complete]
    # Var(e) = 0.7 I + 0.3 J within each family. The block size may
    # decrease when only one child's transmission is callable.
    n = np.bincount(ids, minlength=n_families)
    sums = family_totals(x, ids, n_families)
    precision_x = (x - (0.3 / (0.7 + 0.3 * n[ids]))[:, None] * sums[ids]) / 0.7
    info = x.T @ precision_x
    nuisance = [j for j in range(x.shape[1]) if j != 1]
    direction = np.zeros(x.shape[1])
    direction[1] = 1
    direction[nuisance] = -np.linalg.pinv(info[np.ix_(nuisance, nuisance)]) @ info[nuisance, 1]
    direct_info = info[1] @ direction
    if direct_info <= 1e-10 * max(1., info[1, 1]):
        return None
    w = np.zeros(len(design))
    w[complete] = precision_x @ direction / direct_info
    return w


def check(source, repetitions, seed):
    offspring, variants, _, snp, alleles, _, _, mean, phenotype = make_phenotypes(source, 1200, 473902)
    family, labels = pd.factorize(offspring.FID)
    n_families = len(labels)
    with open_bgen(source / 'observed_9.bgen') as reader:
        sample = pd.Index(reader.samples)
        child = sample.get_indexer(offspring.IID)
        offspring_gt = _first_allele_dosage(reader, child, [snp]).ravel().astype(float)
        sibmean = np.bincount(family, weights=offspring_gt) / np.bincount(family)
        designs = [np.column_stack((np.ones(len(child)), offspring_gt, sibmean[family]))]
        parents = sample.get_indexer(offspring[['FATHER_ID', 'MOTHER_ID']].to_numpy().ravel()).reshape(-1, 2)
        has_parent = parents.max(axis=1) >= 0
        parent = parents[has_parent].max(axis=1)
        with prepare_duo_transmissions(reader, child[has_parent], parent, [snp], mapfile=source / 'map.txt') as calls:
            transmissions = calls.read([snp]).ravel()
        parent_gt = np.rint(_first_allele_dosage(reader, parent, [snp]).ravel())
        called = []
        for role in range(2):
            observed = parents[has_parent, role] >= 0
            x = np.full((len(child), 3), np.nan)
            rows = np.flatnonzero(has_parent)[observed]
            x[rows] = np.column_stack((np.ones(len(rows)), transmissions[observed], parent_gt[observed]))
            designs.append(x)
            called.append(int(np.isfinite(x).all(axis=1).sum()))

    # Explicitly compute the missing-parent haplotype and its family mean.
    # This cohort has a phenotype for every typed offspring.
    joint_designs = []
    joint_rows = np.zeros(len(child), dtype=bool)
    for x in designs[1:]:
        known = np.isfinite(x).all(axis=1)
        u = offspring_gt[known] - x[known, 1]
        n = np.bincount(family[known], minlength=n_families)
        total_u = np.bincount(family[known], weights=u, minlength=n_families)
        eligible = known & (n[family] >= 2)
        rows = np.flatnonzero(eligible)
        joint = np.full((len(child), 4), np.nan)
        ubar = total_u[family[rows]] / n[family[rows]]
        # Write the two centered contrasts explicitly. A common slope
        # multiplies their sum, with Gp and Ubar as nuisance predictors.
        direct = x[rows, 1] - .5*x[rows, 2] + (offspring_gt[rows] - x[rows, 1] - ubar)
        joint[rows] = np.column_stack((np.ones(len(rows)), direct, x[rows, 2], ubar))
        joint_designs.append(joint)
        joint_rows |= eligible
    fallback = [np.where(joint_rows[:, None], np.nan, x) for x in designs]
    joint_designs = fallback + joint_designs
    names = ['sibling', 'paternal_transmission', 'maternal_transmission']
    joint_names = [*names, 'paternal_joint', 'maternal_joint']
    report = dict(snp=str(variants[snp]), effect_allele=str(alleles[0]), seed=seed,
                  null_repetitions=repetitions, n_offspring=int(len(child)), n_joint=int(joint_rows.sum()),
                  n_called_transmission=called)
    report['overlap'] = assess(designs, names, family, n_families, mean, phenotype, repetitions, seed)
    report['joint'] = assess(joint_designs, joint_names, family, n_families, mean, phenotype, repetitions, seed)
    return report


def assess(designs, names, family, n_families, mean, phenotype, repetitions, seed):
    columns, used = [], []
    for x, name in zip(designs, names):
        w = coefficient_weights(x, family, n_families)
        if w is not None:
            columns.append(w)
            used.append(name)
    weights = np.column_stack(columns)
    sums = family_totals(weights, family, n_families)
    covariance = 0.7 * weights.T @ weights + 0.3 * sums.T @ sums
    sd = np.sqrt(np.diag(covariance))
    rng = np.random.default_rng(seed)
    null_estimates = np.empty((repetitions, len(used)))
    for start in range(0, repetitions, 64):
        stop = min(repetitions, start + 64)
        shared = rng.normal(size=(n_families, stop - start))
        residual = rng.normal(size=(len(family), stop - start))
        null_estimates[start:stop] = (weights.T @ (np.sqrt(0.3) * shared[family] + np.sqrt(0.7) * residual)).T
    result = dict(designs=used, correlation=(covariance / np.outer(sd, sd)).tolist())
    for name, assumed in [('accounting_for_overlap', covariance), ('assuming_independence', np.diag(sd**2))]:
        precision = np.linalg.solve(assumed, np.ones(len(used)))
        coef = precision / precision.sum()
        se = np.sqrt(1 / precision.sum())
        draws = null_estimates @ coef
        result[name] = dict(weights=coef.tolist(), realized_dge=float(phenotype @ weights @ coef),
                            conditional_mean_dge=float(mean @ weights @ coef), reported_se=float(se),
                            exact_sd=float(np.sqrt(coef @ covariance @ coef)), null_sd=float(draws.std(ddof=1)),
                            null_95_coverage=float(np.mean(np.abs(draws) <= 1.95996398454 * se)))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True, help='Prepared chromosome 9 storage benchmark directory')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--repetitions', type=int, default=10000)
    parser.add_argument('--seed', type=int, default=198912)
    args = parser.parse_args()
    if args.repetitions < 2:
        parser.error('--repetitions must be at least 2')
    result = check(args.data, args.repetitions, args.seed)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
