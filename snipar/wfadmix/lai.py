"""Stream phased FLARE or Gnomix local ancestry into the WFAdmix marker table."""

import argparse
import gzip
import io
from contextlib import contextmanager
from itertools import zip_longest
from pathlib import Path
from tempfile import TemporaryDirectory


def _open(path):
    return (gzip.open if str(path).endswith((".gz", ".bgz")) else open)(path, "rt")


@contextmanager
def _output(path):
    # A late format error must not leave a seemingly valid partial data set.
    path = Path(path)
    with TemporaryDirectory(dir=path.parent) as tmp:
        out = Path(tmp) / path.name
        with out.open("wb") as raw:
            handle = (gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)
                      if path.suffix == ".gz" else raw)
            with io.TextIOWrapper(handle) as f:
                yield f
        out.replace(path)


def _header(f):
    labels = None
    for line in f:
        if line.startswith("##ANCESTRY="):
            if labels is not None:
                raise ValueError("Duplicate ANCESTRY header")
            pairs = [p.split("=") for p in line.strip().split("=", 1)[1].strip("<>").split(",")]
            indexed = {int(i): label for label, i in pairs}
            if sorted(indexed) != list(range(len(pairs))):
                raise ValueError("Ancestry codes must be consecutive from 0")
            labels = [indexed[i] for i in range(len(pairs))]
        if line.startswith("#CHROM\t"):
            samples = line.rstrip("\r\n").split("\t")[9:]
            if not samples or len(set(samples)) != len(samples) or "" in samples:
                raise ValueError("Expected unique, nonempty VCF sample IDs")
            return samples, labels
    raise ValueError("Missing #CHROM")


def _confidence(value, index, k):
    p = list(map(float, value.split(",")))
    # FLARE rounds posterior entries independently to two decimal places.
    if (len(p) != k or any(not 0 <= x <= 1 for x in p)
            or abs(sum(p) - 1) > .00501 * k or p[index] < max(p)):
        raise ValueError("Invalid posterior vector or disagreement with hard call")
    return str(p[index])


def _rows(f, samples, labels, allow_hard):
    last = (0, 0)
    for line in f:
        data = line.rstrip("\r\n").split("\t")
        if len(data) != 9 + len(samples):
            raise ValueError("VCF sample count mismatch")
        chrom, pos = data[:2]
        key = int(chrom.removeprefix("chr")), int(pos)
        if key <= last or not 1 <= key[0] <= 22 or key[1] <= 0:
            raise ValueError("Need sorted unique autosomal markers")
        if "," in data[4] or data[6] not in ("PASS", "."):
            raise ValueError("Use clean biallelic inputs")
        last = key
        fmt = data[8].split(":")
        gt, a, b = (fmt.index(x) for x in ("GT", "AN1", "AN2"))
        probs = "ANP1" in fmt or "ANP2" in fmt
        if probs:
            p, q = fmt.index("ANP1"), fmt.index("ANP2")
        elif not allow_hard:
            raise ValueError("No probabilities. Run FLARE with probs=true or specify --allow-hard")
        for sample, field in zip(samples, data[9:]):
            parts = field.split(":")
            if len(parts) != len(fmt) or parts[gt] not in ("0|0", "0|1", "1|0", "1|1"):
                raise ValueError("Missing fields or unphased GT")
            i, j = int(parts[a]), int(parts[b])
            if min(i, j) < 0 or max(i, j) >= len(labels):
                raise ValueError("Unknown ancestry code")
            x = _confidence(parts[p], i, len(labels)) if probs else "NA"
            y = _confidence(parts[q], j, len(labels)) if probs else "NA"
            yield (chrom, pos, sample, labels[i], labels[j], x, y), (data[3], data[4], parts[gt])
    if last == (0, 0):
        raise ValueError("Empty VCF")


def _check_phase(rows, path, samples):
    """Check every allele and haplotype against the same marker/sample grid."""
    with _open(path) as f:
        if _header(f)[0] != samples:
            raise ValueError("Phased VCF sample order mismatch")

        def ordered_genotypes():
            for line in f:
                data = line.rstrip("\r\n").split("\t")
                idx = data[8].split(":").index("GT")
                if len(data) != 9 + len(samples):
                    raise ValueError("Phased VCF sample count mismatch")
                for call in data[9:]:
                    yield (data[0], data[1], data[3], data[4], call.split(":")[idx])

        for result, expected in zip_longest(rows, ordered_genotypes()):
            if result is None or result[0][:2] + result[1] != expected:
                raise ValueError("Phased marker, allele or GT mismatch")
            yield result


def convert(input_path, out, labels=None, allow_hard=False, phased=None):
    """Use labels only for files lacking a codebook or to assert its order."""
    if Path(out).resolve() in {Path(p).resolve() for p in (input_path, phased) if p}:
        raise ValueError("Output must differ from input")
    with _open(input_path) as f, _output(out) as writer:
        samples, header = _header(f)
        if header is not None and labels is not None and list(labels) != header:
            raise ValueError("Supplied labels contradict VCF header")
        labels = labels or header
        if (not labels or len(labels) < 2 or len(set(labels)) != len(labels)
                or any(not name or name.strip() != name for name in labels)):
            raise ValueError("Expected unique source labels via ##ANCESTRY or --labels")
        rows = _rows(f, samples, labels, allow_hard)
        if phased:
            rows = _check_phase(rows, phased, samples)
        writer.write("chrom\tpos\tsample\thap1\thap2\tconf1\tconf2\n")
        for row, _ in rows:
            writer.write("\t".join(row) + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="pgs.py --transmission lai", description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    gnomix = sub.add_parser("gnomix", help="Read unmodified Gnomix windows on an exact grid")
    gnomix.add_argument("--prefix", required=True, help="Shared path before .msp and .fb")
    gnomix.add_argument("--phased", required=True, help="Exact oriented GT-only query VCF")
    gnomix.add_argument("--manifest", required=True, help="Run JSON with phase=false and SHA256 hashes")
    gnomix.add_argument("--out", required=True)
    cmd = sub.add_parser("convert", help="Read FLARE ancestry VCFs")
    cmd.add_argument("--input", required=True, help="FLARE .anc.vcf[.gz]")
    cmd.add_argument("--out", required=True, help="Output .tsv[.gz]")
    cmd.add_argument("--labels", help="Comma-separated source names in integer code order")
    cmd.add_argument("--allow-hard", action="store_true", help="Emit NA when ANP fields are absent")
    cmd.add_argument("--phased", help="Check exact marker, allele, sample and GT phase match")
    args = parser.parse_args(argv)
    if args.action == "gnomix":
        from .gnomix import convert as from_windows
        return from_windows(args.prefix, args.phased, args.manifest, args.out)
    convert(args.input, args.out, args.labels.split(",") if args.labels else None,
            args.allow_hard, args.phased)


if __name__ == "__main__":
    main()
