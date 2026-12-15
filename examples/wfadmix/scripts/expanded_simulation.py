"""Synthetic-only sensitivity run. Reads no external inputs and writes aggregate results only."""
import json
import platform
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np
import scipy

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from experiments.simulate import run

NAMES = ["baseline", "null", "weak_individual", "null_weak_individual", "joint_similarity",
         "null_similarity", "joint_concordance", "mixed", "mixed_assort", "mixed_recruited",
         "heterogeneous", "switch"]
FAMILIES = 2000
REPS = 800
SEED = 109879


def simulate(name):
    run(Path("aggregate")/name, FAMILIES, REPS, SEED, [name])
    return name


if __name__ == "__main__":
    out = Path("aggregate")
    out.mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        names = list(pool.map(simulate, NAMES))
    for filename in ("summary.tsv", "diagnostics.tsv"):
        with (out/filename).open("w") as dest:
            for j, name in enumerate(names):
                rows = (out/name/filename).read_text().splitlines()
                print(*rows[int(j>0):], sep="\n", file=dest)
    settings = dict(numpy=np.__version__, scipy=scipy.__version__, python=platform.python_version(),
                    families=FAMILIES, reps=REPS, seed=SEED,
                    scenarios=[json.loads((out/name/"settings.json").read_text())["scenarios"][0]
                               for name in names])
    (out/"settings.json").write_text(json.dumps(settings, indent=2)+"\n")
