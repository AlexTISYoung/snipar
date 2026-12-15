"""Convert Gnomix MSP and FB windows on one exact phased chromosome grid.

Run without Gnofix. A producing wrapper must bind both output files to
the query digest because Gnomix window files omit the actual GTs.
"""
import json
from itertools import zip_longest
from pathlib import Path

import numpy as np

from .lai import _open, _output, _header
from .phase import digest


def _integer(text):
    value = float(text.removeprefix("chr"))
    if not value.is_integer():
        raise ValueError("Invalid integer field in Gnomix window")
    return int(value)


def _headers(msp, fb, samples):
    pops = fb.readline().rstrip("\r\n").split("\t")
    labels = pops[1:]
    if (pops[0] != "#reference_panel_population:" or len(set(labels)) != len(labels)
            or len(labels) < 2 or any(not x or x.strip() != x for x in labels)):
        raise ValueError("Invalid FB ancestry order")
    order = "\t".join(f"{s}={i}" for i, s in enumerate(labels))
    if msp.readline().rstrip("\r\n") != "#Subpopulation order/codes: " + order:
        raise ValueError("MSP and FB source labels disagree")
    genotypes = [s+"."+h for s in samples for h in ("0", "1")]
    probs = [f"{s}:::hap{h}:::{k}" for s in samples for h in (1, 2) for k in labels]
    mh = msp.readline().rstrip("\r\n").split("\t")
    fh = fb.readline().rstrip("\r\n").split("\t")
    if (mh[:6] != ["#chm","spos","epos","sgpos","egpos","n snps"] or mh[6:] != genotypes
            or fh[4:] != probs):
        raise ValueError("Incorrect Gnomix header, sample order or haplotype order")
    return np.asarray(labels)


def convert(prefix, phased, manifest, out):
    fbpath, msppath = Path(str(prefix)+".fb"), Path(str(prefix)+".msp")
    artifacts = {"phased": Path(phased), "fb": fbpath, "msp": msppath}
    if Path(out).resolve() in {p.resolve() for p in [*artifacts.values(), Path(manifest)]}:
        raise ValueError("Use a separate output file")
    info = json.loads(Path(manifest).read_text())
    if info.get("phase") is not False:
        raise ValueError("Require Gnomix with phase=false to preserve copy order")
    for key, path in artifacts.items():
        if digest(path) != info.get(key+"_sha256"):
            raise ValueError(f"Wrong {key} file for the Gnomix manifest")
    with _open(phased) as vcf, msppath.open() as msp, fbpath.open() as fb, _output(out) as writer:
        samples = _header(vcf)[0]
        labels = _headers(msp, fb, samples)
        writer.write("chrom\tpos\tsample\thap1\thap2\tconf1\tconf2\n")
        last, chromosome = 0, None
        for row, scores in zip_longest(msp, fb):
            if row is None or scores is None:
                raise ValueError("Unpaired MSP and FB rows")
            c, begin, end, _, _, count, calls = row.rstrip("\r\n").split("\t", 6)
            cp, mid, _, _, values = scores.rstrip("\r\n").split("\t", 4)
            c, begin, end, count = map(_integer, (c, begin, end, count))
            if chromosome is None:
                chromosome = c
            if (c != chromosome or not 1 <= c <= 22 or _integer(cp) != c or count < 1
                    or begin <= last or end < begin or _integer(mid) != round((begin+end)/2)):
                raise ValueError("Unordered or inconsistent Gnomix intervals")
            p = np.asarray(values.split("\t"), dtype=float).reshape(len(samples), 2, len(labels))
            hard = np.asarray(list(map(_integer, calls.split("\t")))).reshape(len(samples), 2)
            if (not np.all((p >= 0) & (p <= 1)) or np.max(abs(p.sum(2)-1)) > .002
                    or not np.array_equal(hard, p.argmax(axis=2))):
                raise ValueError("Invalid Gnomix probabilities or disagreement with MSP calls")
            block = "".join(f"{s}\t{a}\t{b}\t{x:.7g}\t{y:.7g}\n"
                            for s, (a,b), (x,y) in zip(samples, labels[hard], p.max(2)))
            for i in range(count):
                data = next(vcf, "").rstrip("\r\n").split("\t")
                if len(data) != 9+len(samples) or _integer(data[0]) != c:
                    raise ValueError("Different VCF sample count, chromosome or grid")
                pos = int(data[1])
                if (pos <= last or not begin <= pos <= end or (i == 0 and pos != begin)
                        or (i == count-1 and pos != end)):
                    raise ValueError("Different VCF and Gnomix marker grid")
                if (data[8] != "GT" or data[6] not in ("PASS", ".") or "," in data[4]
                        or not set(data[9:]) <= {"0|0","0|1","1|0","1|1"}):
                    raise ValueError("Use the clean GT-only pedigree-phased VCF")
                last = pos
                key = f"{data[0]}\t{pos}\t"
                writer.write(key + block[:-1].replace("\n", "\n"+key) + "\n")
        if not last or next(vcf, None) is not None:
            raise ValueError("Missing Gnomix windows")
