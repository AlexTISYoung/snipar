"""Generate a synthetic CDR directory for an offline integration test.

Keep the GRDR extended pedigrees, split VCFs and clinical missingness. Add
unrelated samples with two distinguishable frequency profiles. This exercises
the learned-model interfaces. It has no known ancestral effect in the families.
"""
import argparse
import gzip
import os
from pathlib import Path
import subprocess
import sys

import numpy as np


def make(root, rdr, bcftools, sites):
    sys.path.insert(0, str(rdr.resolve(strict=True)))
    import v9_fixture

    # v9_fixture refuses an existing path. Only edit files created by that call.
    v9_fixture.make(argparse.Namespace(out=root, sites=sites, bcftools=bcftools))
    rng = np.random.default_rng(6179)
    ids = [str(i) for i in range(40000, 40060)]
    directory = root / "release/wgs/short_read/snpindel/aux/phasing"
    for shard in sorted(directory.glob("*.vcf.gz")):
        plain = shard.with_suffix("")
        with gzip.open(shard, "rt") as source, plain.open("x") as out:
            for line in source:
                if line.startswith("##"):
                    out.write(line)
                    continue
                if line.startswith("#CHROM"):
                    extra = ids
                else:
                    # Two anonymous donor pools with alternating frequency polarity.
                    p = np.repeat(rng.permutation([.15, .55]), len(ids) // 2)
                    alleles = (rng.random((2, len(ids))) < p).astype(int)
                    extra = (f"{a}|{b}" for a, b in alleles.T)
                out.write(line.rstrip() + "\t" + "\t".join(extra) + "\n")
        subprocess.run([bcftools, "view", "-Oz", "-o", shard, plain], check=True)
        subprocess.run([bcftools, "index", "-ft", shard], check=True)
        plain.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--rdr", type=Path,
                        default=os.environ.get("RDR_AOU", Path(__file__).resolve().parents[2] / "rdr_aou"))
    parser.add_argument("--bcftools", default=os.environ.get("BCFTOOLS", "bcftools"))
    parser.add_argument("--sites", type=int, default=3000)
    args = parser.parse_args()
    make(args.out, args.rdr, args.bcftools, args.sites)
