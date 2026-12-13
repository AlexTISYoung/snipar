"""Build the bundled GRCh38 crossover curves from the two public rate tables.

Download maps.pat.tsv and maps.mat.tsv from the v1.0.0 release of
https://github.com/DecodeGenetics/PalssonEtAl_Nature_2024/tree/v1.0.0/data/maps
and supply their directory as the only argument. The numeric cMperMb
column reports the sex-specific crossover rates of Halldorsson et al.
(2019, doi:10.1126/science.aau1043). Do not use the non-crossover column.
"""
from decimal import Decimal
from pathlib import Path
import csv
import hashlib
import sys

HASHES = {
    "maps.pat.tsv": "12f61601315a31c1dd59839a9d2fc1076c3bfc8840a34dccfad3fd4134595fcf",
    "maps.mat.tsv": "060580365d0629b340ac54ba958f39654ee51a6359db839cde55d0eb81577d49",
}


def load(path, digest):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError(f"Unexpected SHA256 for {path}")
    rates = {}
    reader = csv.DictReader((x for x in raw.decode().splitlines() if not x.startswith("#")), delimiter="\t")
    for row in reader:
        code = int(row["Chr"].removeprefix("chr"))
        pos = int(row["pos"])
        rate = Decimal(row["cMperMb"])
        if code not in range(1, 23) or pos != 500000 + len(rates.get(code, [])) * 1000000 or rate < 0:
            raise ValueError("Unexpected autosomal 1 Mb crossover data")
        rates.setdefault(code, []).append(rate)
    return rates


def build(directory):
    paternal, maternal = [load(directory / path, digest) for path, digest in HASHES.items()]
    rows = ["chrom\tbp\tpaternal_cM\tmaternal_cM"]
    for chrom in range(1, 23):
        if len(paternal[chrom]) != len(maternal[chrom]):
            raise ValueError("Mismatched crossover windows")
        x = y = Decimal(0)
        rows.append(f"{chrom}\t0\t0\t0")
        for j, (p, m) in enumerate(zip(paternal[chrom], maternal[chrom]), 1):
            x += p
            y += m
            rows.append(f"{chrom}\t{j*1000000}\t{x:f}\t{y:f}")
    return "\n".join(rows) + "\n"


if __name__ == "__main__":
    target = Path(__file__).resolve().parents[1] / "snipar/util_data/decode_map/crossovers.tsv"
    target.write_text(build(Path(sys.argv[1])), encoding="utf-8")
