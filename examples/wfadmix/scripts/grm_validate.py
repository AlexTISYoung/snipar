"""Monte Carlo check of the synthetic sparse REML regressions."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from grm_demo import generate

from snipar.wfadmix.grm import fit_grm


def run(out, families, repetitions, seed):
    estimates, standard, robust, components = [], [], [], []
    with TemporaryDirectory() as scratch:
        root = Path(scratch)
        for i in range(repetitions):
            generate(root, families, seed+i)
            result = fit_grm(root/"scores.tsv", ["A", "B"], "C", ["covariate"], root/"relatives.seg")
            fit = result["models"]["pooled"]
            estimates.append(fit["beta"])
            standard.append(fit)
            robust.append(fit["component_sandwich"])
            components.append([result["variance_components"][key] for key in ["grm","family","residual"]])
    target = np.array([.9, -.7])
    errors = np.array(estimates) - target

    def summary(fits):
        covered = np.array([(np.array(v["lower"]) <= target) & (target <= np.array(v["upper"])) for v in fits])
        return dict(mean_se=np.mean([v["se"] for v in fits], axis=0).tolist(),
                    coverage=covered.mean(axis=0).tolist())

    report = dict(families=families, repetitions=repetitions, seed=seed, axes=["A", "B"], baseline="C",
                  target=target.tolist(), bias=errors.mean(axis=0).tolist(),
                  mcse_bias=(errors.std(axis=0,ddof=1)/np.sqrt(repetitions)).tolist(),
                  empirical_sd=errors.std(axis=0,ddof=1).tolist(),
                  model=summary(standard), graph_sandwich=summary(robust),
                  variance_means=np.mean(components, axis=0).tolist(),
                  variance_boundary_frequency=(np.asarray(components) <= 1e-8).mean(axis=0).tolist())
    out.parent.mkdir(exist_ok=True, parents=True)
    out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--families", type=int, default=240)
    parser.add_argument("--repetitions", type=int, default=250)
    parser.add_argument("--seed", type=int, default=2940)
    run(**vars(parser.parse_args()))
