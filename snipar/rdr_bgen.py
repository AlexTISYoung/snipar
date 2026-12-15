"""Stream phased BGEN to marker GRDR or a phased VCF pipe for segment callers.

The first listed allele is coded 0 and the second 1. The input must already
have the intended allele ordering, strand, genome build and copy orientation.
"""
import argparse
from contextlib import ExitStack, redirect_stdout
from pathlib import Path
import sys

import numpy as np

from .read.bgen import read_diploid_probabilities
from .read.variants import bgen_variant_ids
from .utilities import open_bgen


def _paths(specs, chromosomes=range(1, 23)):
    paths = []
    for spec in specs:
        pattern = str(spec)
        if not pattern.endswith(".bgen"):
            pattern += ".bgen"
        if "@" in pattern:
            found = [(Path(pattern.replace("@", str(c))), str(c)) for c in chromosomes]
            found = [(p, c) for p, c in found if p.is_file()]
            if not found:
                raise ValueError(f"No autosomal BGEN files match {pattern}")
            print("BGEN inputs:", *(p for p, _ in found), file=sys.stderr)
            paths.extend(found)
        else:
            paths.append((Path(pattern), str(chromosomes[0]) if len(chromosomes) == 1 else None))
    if not paths or len(set(p.resolve() for p, _ in paths)) != len(paths):
        raise ValueError("Supply distinct phased BGEN files")
    return paths


def _samples(reader):
    ids = [str(x) for x in reader.samples]
    if (
        not ids
        or len(set(ids)) != len(ids)
        or any(not x or len(x.split()) != 1 or x.strip() != x for x in ids)
    ):
        raise ValueError("Expected unique, nonempty BGEN sample IDs without whitespace")
    return ids


def _autosome(label):
    c = str(label).removeprefix("chr").lstrip("0")
    return c if c.isdecimal() and len(c) <= 2 and 1 <= int(c) <= 22 else None


def _read(reader, rows, variants):
    """Require two confident haploid calls, preserving the two BGEN slots."""
    prob = read_diploid_probabilities(reader, rows, np.asarray(variants, np.intp), True)
    if prob.shape != (len(rows), len(variants), 4):
        raise ValueError("Expected phased diploid biallelic BGEN records")
    # Match the >0.99 rule in decode_phased_genotypes, but in VCF ALT coding.
    alt = prob[:, :, 1::2] > np.float32(0.99)
    ref = prob[:, :, ::2] > np.float32(0.99)
    valid = (alt ^ ref).all(axis=2)
    copies = np.ascontiguousarray(alt.transpose(1, 0, 2), dtype=np.int8)
    copies[~valid.T] = -1
    dosage = copies.sum(axis=2, dtype=np.int8)
    dosage[~valid.T] = -1
    return dosage, copies


def phased_bgen(specs, block_size, *, keep=None, chrom=None, targets=None,
                chromosomes=range(1, 23), duos=(), origin_map=None, threads=1):
    """Read GRDR blocks, matching sample IDs and bounding probability workspace."""
    from .rdr_snp_matrices import SNPBlock, CANONICAL

    paths = _paths(specs, chromosomes)
    allowed = set(map(str, chromosomes))
    with open_bgen(str(paths[0][0])) as reader:
        roster = _samples(reader)
    samples = roster if keep is None else list(keep)
    if not samples or len(samples) != len(set(samples)):
        raise ValueError("Expected nonempty, distinct selected BGEN IDs")
    requested = _autosome(chrom) if chrom is not None else None
    if chrom is not None and requested is None:
        raise ValueError(f"Expected a BGEN autosome, got {chrom}")
    # Four float32 probabilities per person per variant, up to 16 MiB per tile.
    width = max(1, min(block_size, 16 * 1024**2 // (16 * len(samples))))

    def stream():
        seen = set()
        for path, fallback in paths:
            with ExitStack() as stack:
                reader = stack.enter_context(open_bgen(str(path)))
                ids = _samples(reader)
                lookup = {s: i for i, s in enumerate(ids)}
                if (keep is None and len(ids) != len(samples)) or any(i not in lookup for i in samples):
                    raise ValueError(
                        f"BGEN sample sets differ or requested samples are missing in {path}"
                    )
                rows = np.asarray([lookup[i] for i in samples], np.intp)
                primary, aliases = bgen_variant_ids(reader)
                labels = np.asarray(reader.chromosomes, dtype=str)
                if fallback is not None:
                    labels = np.where(labels == "", fallback, labels)
                columns = (labels, reader.positions, reader.allele_ids, primary)
                transmissions = None
                if duos:
                    from .imputation.duo_transmit import prepare_duo_transmissions

                    # HMM uses every biallelic flank, before the GRDR site filters.
                    # Use raw sample and variant indices, even after reordering.
                    children = [lookup[k] for k, _ in duos]
                    parents = [lookup[p] for _, p in duos]
                    markers = np.fromiter((_autosome(c) in allowed for c in columns[0]), bool)
                    selected = np.flatnonzero(markers)
                    present = {_autosome(c) for c in np.unique(np.asarray(columns[0])[selected])}
                    if seen & present:
                        raise ValueError("Automatic origins require a single phased source per chromosome")
                    seen.update(present)
                    transmissions = stack.enter_context(prepare_duo_transmissions(
                        reader, children, parents, selected, mapfile=origin_map, threads=threads,
                        chromosome_fallback=fallback,
                    ))
                batch = []

                def form():
                    ix, vid, c, bp, ref, alt = zip(*batch)
                    d, h = _read(reader, rows, ix)
                    transmitted = None
                    if transmissions is not None:
                        # Robust GWAS counts the first allele, GRDR the second.
                        first = transmissions.read(ix).T
                        transmitted = np.where(np.isfinite(first), 1 - first, -1).astype(np.int8)
                    return SNPBlock(vid, c, bp, d, h, ref=ref, alt=alt, transmitted=transmitted)

                for j, (c, bp, alleles, ident) in enumerate(zip(*columns, strict=True)):
                    c = _autosome(c)
                    if c not in allowed or (requested and c != requested):
                        continue
                    bp = int(bp)
                    if targets is not None and bp not in targets:
                        continue
                    a = str(alleles).upper().split(",")
                    if len(a) != 2 or a[0] == a[1] or any(v not in CANONICAL for v in a):
                        continue
                    if bp < 1:
                        raise ValueError(f"Invalid BGEN marker position on chromosome {c}")
                    if ident in ("", ".") and aliases is not None:
                        ident = aliases[j]
                    if ident in ("", "."):
                        ident = f"{c}:{bp}:{a[0]}:{a[1]}"
                    if any(t.isspace() for t in str(ident)):
                        raise ValueError("BGEN marker IDs must not contain whitespace")
                    batch.append((j, str(ident), c, bp, *a))
                    if len(batch) == width:
                        yield form()
                        batch = []
                if batch:
                    yield form()

    return samples, stream()


def export_scaffold(bgen, chrom, ids, scaffold, lo, hi, output):
    """Export just the requested sample and site intersection, in requested ID order."""
    with open(ids) as f:
        people = [line.strip() for line in f if line.strip()]
    if str(scaffold) == "all":
        selected = range(lo,hi+1)
    else:
        selected = set()
        with open(scaffold) as f:
            for line in f:
                if line.strip() and not line.startswith("#"):
                    contig, bp, *_ = line.split()
                    if _autosome(contig) == _autosome(chrom) and lo <= int(bp) <= hi:
                        selected.add(int(bp))
    if not selected:
        raise ValueError(f"No matching BGEN scaffold positions for {chrom}")
    samples, blocks = phased_bgen([bgen], 256, keep=people, chrom=chrom, targets=selected)
    output.write("##fileformat=VCFv4.2\n")
    output.write(f"##contig=<ID={chrom}>\n")
    output.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    output.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
    codes = np.asarray([b"0|0\t", b"0|1\t", b"1|0\t", b"1|1\t", b".|.\t"], dtype="S4")
    last = 0
    for block in blocks:
        for bp, marker, ref, alt, hp in zip(
            block.pos, block.variant_ids, block.ref, block.alt, block.haplotypes
        ):
            if bp < last:
                raise ValueError("BGEN IBD scaffold must be sorted by position")
            last = bp
            ix = np.where(hp[:, 0] < 0, 4, 2 * hp[:, 0] + hp[:, 1])
            gt = codes[ix].tobytes()[:-1].decode("ascii")
            output.write(f"{chrom}\t{bp}\t{marker}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}\n")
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
