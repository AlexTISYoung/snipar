"""Stream phased BGEN to marker GRDR or a phased VCF pipe for segment callers.

The first listed allele is coded 0 and the second 1. The input must already
have the intended allele ordering, strand, genome build and copy orientation.
"""
import argparse
from contextlib import redirect_stdout
import sys

from snipar.tables import participant_ids
from snipar.vcf import PhasedVCFWriter

from .read.bgen import autosome, phased_bgen


def export_scaffold(bgen, chrom, ids, scaffold, lo, hi, output):
    """Export just the requested sample and site intersection, in requested ID order."""
    people = list(participant_ids(ids))
    if str(scaffold) == "all":
        selected = range(lo,hi+1)
    else:
        selected = set()
        with open(scaffold) as f:
            for line in f:
                if line.strip() and not line.startswith("#"):
                    contig, bp, *_ = line.split()
                    if autosome(contig) == autosome(chrom) and lo <= int(bp) <= hi:
                        selected.add(int(bp))
    if not selected:
        raise ValueError(f"No matching BGEN scaffold positions for {chrom}")
    samples, blocks = phased_bgen([bgen], 256, keep=people, chrom=chrom, targets=selected)
    contig = str(chrom).encode()
    writer = PhasedVCFWriter(output, [sample.encode() for sample in samples], contig, text=True)
    last = 0
    for block in blocks:
        for bp, marker, ref, alt, hp in zip(
            block.pos, block.variant_ids, block.ref, block.alt, block.haplotypes
        ):
            if bp < last:
                raise ValueError("BGEN IBD scaffold must be sorted by position")
            last = bp
            writer.write(contig, bp, marker.encode(), ref.encode(), alt.encode(), hp[:, 0], hp[:, 1])
    if not last:
        raise ValueError(f"No usable phased BGEN sites for {chrom} on the specified map and scaffold")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Pipe phased BGEN scaffold calls to VCF for hap-IBD")
    for name in ("bgen", "chrom", "ids", "scaffold"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--lo", type=int, required=True)
    parser.add_argument("--hi", type=int, required=True)
    args = parser.parse_args(argv)
    # Older BGEN readers can emit .sample discovery warnings on stdout.
    output = sys.stdout
    with redirect_stdout(sys.stderr):
        export_scaffold(**vars(args), output=output)


if __name__ == "__main__":
    main()
