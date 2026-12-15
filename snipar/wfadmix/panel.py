"""Select putative anonymous FLARE donors using a frozen discovery model."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .lai import _output
from .learn import MODEL, _project_q, _read
from .phase import digest


def _reference(path, sites, gt, retained, samples):
    """Rebuild a minimal VCF from validated GT. Never carry sample or site annotations."""
    allele_pairs = np.array(["0|0", "0|1", "1|0", "1|1"])
    with _output(path) as out:
        print("##fileformat=VCFv4.2", file=out)
        for chrom in dict.fromkeys(sites["chrom"]):
            print(f"##contig=<ID={chrom}>", file=out)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">', file=out)
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
              *samples, sep="\t", file=out)
        for site, row in zip(sites, gt):
            codes = 2 * row[retained, 0] + row[retained, 1]
            print(site["chrom"], site["pos"], ".", site["ref"], site["alt"], ".", "PASS", ".",
                  "GT", *allele_pairs[codes], sep="\t", file=out)


def build(model, vcf, map_path, out, min_membership=.60, min_donors=10, unrelated=None):
    """Write a private reference VCF, panel key, ordered source labels and aggregate audit."""
    if not .5 < min_membership <= 1 or min_donors < 2:
        raise ValueError("Require membership in (0.5, 1] and at least two donors per component")
    out = Path(out)
    if out.exists() or out.is_symlink():
        raise FileExistsError("Use a new private panel directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp)
        people, grid, gt = _read(vcf, map_path, stage, unrelated)
        if any(not s.isprintable() or any(c.isspace() for c in s) or s.startswith("#") for s in people):
            raise ValueError("Expected nonempty, whitespace-free sample names without comment prefixes")
        with np.load(model, allow_pickle=False) as learned:
            if str(learned["version"]) != MODEL or not np.array_equal(learned["grid"], grid):
                raise ValueError("Discovery grid or model version differs. Check alleles, cM and order.")
            f = learned["freq"]
            if (f.ndim != 2 or f.shape[0] != len(grid) or f.shape[1] < 2
                    or not np.all((f > 0) & (f < 1))):
                raise ValueError("Need valid model frequencies for at least two components")
            q = _project_q(gt.sum(2, dtype=np.uint8), f)
        if not np.isfinite(q).all() or not np.allclose(q.sum(1), 1):
            raise ValueError("Invalid inferred mixture proportions")
        retained = np.flatnonzero(q.max(1) >= min_membership)
        labels = q[retained].argmax(1)
        counts = np.bincount(labels, minlength=q.shape[1])
        if counts.min() < min_donors:
            raise ValueError("Insufficient discovery donors for one or more components at this threshold")
        sources = [f"C{k+1}" for k in range(len(counts))]
        samples = [people[i] for i in retained]
        panel = stage / "reference.tsv"
        with panel.open("x") as stream:
            for sample, label in zip(samples, labels):
                print(sample, sources[label], sep="\t", file=stream)
        reference = stage / "reference.vcf.gz"
        _reference(reference, grid, gt, retained, samples)
        del gt
        (stage / "sources.txt").write_text(" ".join(sources) + "\n")
        inputs = dict(model=model, vcf=vcf, map=map_path, reference=reference, panel=panel)
        if unrelated is not None:
            inputs["unrelated"] = unrelated
        info = dict(min_membership=min_membership, min_donors=min_donors, k=len(counts),
                    markers=len(grid), candidates=len(people), sources=sources,
                    retained=counts.tolist(), counts=dict(zip(sources, counts.tolist())),
                    excluded=len(people)-len(samples), sha256={k: digest(v) for k, v in inputs.items()})
        (stage / "diagnostics.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
        # Exclusive creation also protects against a second worker racing for the same output.
        # Publish the success report last. The unfiltered genotype scratch file stays private.
        out.mkdir(mode=0o700, exist_ok=False)
        for name in ("reference.vcf.gz", "reference.tsv", "sources.txt", "diagnostics.json"):
            (stage / name).rename(out / name)
    return info


def main(argv=None):
    parser = argparse.ArgumentParser(prog="pgs.py --transmission learn-panel", description=__doc__)
    parser.add_argument("--model", type=Path, required=True, help="Frozen learn fit model.npz")
    parser.add_argument("--vcf", type=Path, required=True, help="Discovery-only complete phased PASS VCF")
    parser.add_argument("--map", dest="map_path", type=Path, required=True, help="Discovery chrom pos cm TSV")
    parser.add_argument("--unrelated", type=Path, help="Restrict candidates to this discovery roster, one ID per line")
    parser.add_argument("--min-membership", type=float, default=.60)
    parser.add_argument("--min-donors", type=int, default=10, help="Minimum diploid donors per source")
    parser.add_argument("--out", type=Path, required=True, help="New private panel directory")
    build(**vars(parser.parse_args(argv)))


if __name__ == "__main__":
    main()
