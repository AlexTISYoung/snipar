"""Prepare optional GRCh38 transition maps for family IBD.

Map source: Spence & Song, Sci Adv 2019, doi:10.1126/sciadv.aaw9206.
Public GRCh38 archives and SHA256 digests from the stdpopsim HomSap
catalog. No population or participant information is sent by the IBD code.
"""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import sys
import tarfile
import tempfile
from urllib.request import urlopen

import numpy as np

GROUPS = {
    "AFR": ("ACB", "ASW", "ESN", "GWD", "LWK", "MSL", "YRI"),
    "AMR": ("CLM", "MXL", "PEL", "PUR"),
    "EAS": ("CDX", "CHB", "CHS", "JPT", "KHV"),
    "EUR": ("CEU", "FIN", "GBR", "IBS", "TSI"),
    "SAS": ("BEB", "GIH", "ITU", "PJL", "STU"),
}
BASE = "https://stdpopsim.s3-us-west-2.amazonaws.com/genetic_maps/HomSap/"
# https://github.com/popsim-consortium/stdpopsim/blob/main/stdpopsim/catalog/HomSap/genetic_maps.py
SHA256 = {
    "ACB": "588be112b6aac9f82bfb64ea828809051cdf021a627450b2d8c37d7909486903",
    "ASW": "e7017a82e92e87f443cd21c7f1c3ce24168fa5efaa48f8448c8e095d13aebcaf",
    "BEB": "c6f69e6a847af6f88fbf1c82024af6fd5eeb35c167e3a721d9de6d6ff146a3ba",
    "CDX": "37cd4e8ac16775b9c8126dc09ab90840925f47138675d6a5942dd6264d089f6c",
    "CEU": "fcfacc1858bff5a64480982bab0821d47c4c56262310dd85290f907b8ea6b081",
    "CHB": "3836a7853b2e128b6bdbeb0e5eb1ba582975304a9efa10b742be856efdc520a9",
    "CHS": "e0ba174edf944e96f327d799010a5be8ecc110968be6b27fb8f6901d5a413cbb",
    "CLM": "969f04541d90b70e68f75c0edcfffeb00bee2cd97cf7ad598439f18a8d3a0885",
    "ESN": "6310f3860e4ccfcedddc173df2a03400d654ddd83c78eb88ec92e104d00bf40b",
    "FIN": "bb7ac5df072b8b2a4567825c5ee4382b67cae5290f5879a1d7c3f743f244b3f6",
    "GBR": "798daacb41ae538017303f103c39cdb88add7d88eb964922fe6c81406d8aaa64",
    "GIH": "28e4552e485b55b0bc392485cd389a155fa83ee3556f221b3b3377d2c996cbdf",
    "GWD": "f2d57c835ac61763112c15acd9cc8240af7c7fb1d7cfa7543cb65a565da2f62b",
    "IBS": "bbc49af3646b47dd5b58b8ae28716dcce695eb4a9cb223e261f45345b1a051b9",
    "ITU": "050b965efb0b4c9197a289521406586f4207dd4833be9fd429d118f7d061788a",
    "JPT": "e7284218b4bf3e1487b9194c9f243c5dff88f5edbd40247118225a9acc08c76e",
    "KHV": "74cd0bc6bc12c2b59f928c6a3d60773b6118625375266ffba0c89da61c376f55",
    "LWK": "dd3ef07641ad7c8d3bfa74a98a5820f1b70ea74c3e82103663bbe61931bf8579",
    "MSL": "ad5064ee575a10f890c81b9bdbd55128197582db1c9b153b575f5e7fbe542b0d",
    "MXL": "f37b50b940816d9c12429a4b71709b18569e77c1ea4c78d5fed19141751822c3",
    "PEL": "024ac242da742d006a210cbf77c5b8457735a6690dc78cc01686deafe7cb7beb",
    "PJL": "871b518e3b9ca92838e206125e4a1187690018ec5bddeaf39eb2e6f6be5705f1",
    "PUR": "00f87ca1ad6430b272251d3ce5fa93b44a0a50d6472237bcb5dbad2dbcd567b8",
    "STU": "fa9e61492de4c160cf987ac6a8cc3a77efdea751f0f5aa9303a294a37f81cbd7",
    "TSI": "e3cf06041c6ffceb29fbc617c86966948203e166c3399d036c95915e3d5ebdcd",
    "YRI": "2989aecaa086af37cdef9ee2245f12000b3f29c08b5d1a71744578a684fe377f",
}
VERSION = "pyrho-decode-GRCh38-v1"
CHROMS = tuple(range(1, 23))


def cache_path():
    return Path(
        os.environ.get("SNIPAR_MAP_DIR", Path.home() / ".cache" / "snipar" / VERSION)
    ).expanduser()


def populations(labels):
    expanded = set()
    for code in labels:
        label = code.upper()
        if label == "ALL":
            expanded.update(SHA256)
        elif label in SHA256:
            expanded.add(label)
        elif label in GROUPS:
            expanded.update(GROUPS[label])
        else:
            raise ValueError(
                f"Unknown 1000 Genomes map code {code!r}. Use a population or superpopulation code."
            )
    return sorted(expanded)


def reference(chrom):
    """Return the bundled sex-averaged deCODE anchors for an autosome."""
    c = str(chrom).removeprefix("chr").lstrip("0")
    if not c.isdigit() or int(c) not in CHROMS:
        raise ValueError(
            "The bundled GRCh38 map covers chromosomes 1–22. Supply --map for this chromosome."
        )
    path = Path(__file__).parent / "util_data" / "decode_map" / f"chr_{c}.gz"
    rows = np.loadtxt(path, skiprows=1)
    return np.r_[rows[:, 0], rows[-1, 1]].astype(np.int64), np.r_[rows[:, 2], rows[-1, 2]]


def warn_default():
    print(
        "WARNING: Using the bundled sex-averaged deCODE map. This assumes GRCh38 coordinates. "
        "Supply a matching map for other builds.",
        file=sys.stderr,
        flush=True,
    )


def export_reference(chrom, out, fmt="plink", *, warn=True):
    """Export the common scale for programs requiring a physical map file."""
    if warn:
        warn_default()
    bp, cm = reference(chrom)
    if fmt == "plink":
        with open(out, "x") as f:
            for x, y in zip(bp, cm):
                f.write(f"{chrom}\t{chrom}:{x}\t{y:.15g}\t{x}\n")
    elif fmt == "snipar":
        with open(out, "x") as f:
            np.savetxt(
                f,
                np.column_stack((bp, cm)),
                header="pposition\tgposition",
                comments="",
                fmt=["%d", "%.15g"],
                delimiter="\t",
            )
    else:
        raise ValueError("Expected plink or snipar map format")


def calibrate(bp, cm, ref_bp, ref_cm):
    """Place the fine-scale LD map on the broad-scale meiotic map.

    Use the deCODE increment in gaps over 100 kb, at individual raw jumps
    over 0.5 cM, and outside pyrho support. In roughly 1 cM deCODE windows
    distribute the remaining mass in proportion to local pyrho increments.
    Preserve the deCODE distance exactly across each window.
    """
    bp, cm = np.asarray(bp), np.asarray(cm)
    if (
        bp.ndim != 1
        or cm.shape != bp.shape
        or len(bp) < 2
        or not np.isfinite(bp).all()
        or not np.isfinite(cm).all()
        or (np.diff(bp) <= 0).any()
        or (np.diff(cm) < 0).any()
        or cm[-1] <= cm[0]
    ):
        raise ValueError("Invalid or unordered pyrho map")
    knots = np.union1d(ref_bp, bp[(bp > ref_bp[0]) & (bp < ref_bp[-1])])
    ref = np.interp(knots, ref_bp, ref_cm)
    raw = np.interp(knots, bp, cm)
    # Bin on reference anchors, so every population has identical endpoints.
    starts = np.r_[0, 1 + np.flatnonzero(np.diff(np.floor(ref_cm)))]
    limits = np.union1d(ref_bp[starts], ref_bp[-1])
    windows = np.searchsorted(limits, knots[:-1], side="right") - 1
    j = np.searchsorted(bp, knots[:-1], side="right") - 1
    eligible = (j >= 0) & (j < len(bp) - 1)
    valid = (np.diff(bp) <= 100_000) & (np.diff(cm) <= 0.5)
    eligible[eligible] = valid[j[eligible]]
    target, mass = np.diff(ref), np.diff(raw)
    r = np.bincount(windows, weights=target * eligible)
    p = np.bincount(windows, weights=mass * eligible)
    ok = eligible & (p[windows] > 0)
    target[ok] = mass[ok] * r[windows[ok]] / p[windows[ok]]
    calibrated = ref[0] + np.r_[0.0, target.cumsum()]
    if not np.allclose(
        calibrated[np.searchsorted(knots, limits)], np.interp(limits, ref_bp, ref_cm), rtol=0, atol=1e-8
    ):
        raise ValueError("Ancestry map failed reference calibration")
    return knots.astype(np.int32), calibrated


def _prepare_one(pop, archive, directory, refs):
    with open(archive, "rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHA256[pop]:
            raise ValueError(f"SHA256 mismatch for {pop}. Check the archive before retrying.")
        f.seek(0)
        expected = {f"Pyrho{pop}_GRCh38_chr{n}.txt": n for n in CHROMS}
        data = {}
        with tarfile.open(fileobj=f, mode="r|gz") as tar:
            for member in tar:
                n = expected.pop(member.name, None)
                if not n or not member.isfile():
                    raise ValueError(f"Unexpected member in the verified {pop} archive")
                with tar.extractfile(member) as stream:
                    bp, cm = np.loadtxt(stream, usecols=(1, 3), skiprows=1, unpack=True)
                if np.any(bp != np.floor(bp)):
                    raise ValueError("Non-integer position in pyrho map")
                data[f"bp{n}"], data[f"cm{n}"] = calibrate(bp.astype(np.int64), cm, *refs[n])
        if expected:
            raise ValueError(f"Missing autosomes in {pop} archive")
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        out = Path(tmp) / f"{pop}.npz"
        np.savez_compressed(out, version=VERSION, source_sha256=SHA256[pop], **data)
        out.replace(directory / out.name)


def load_population(directory, pop, chrom):
    path = Path(directory) / f"{pop}.npz"
    if not path.is_file():
        raise FileNotFoundError(
            f"Missing {path}. Run snipar-maps prepare --groups {pop} --out {directory} "
            "or supply a custom --ancestry-maps manifest."
        )
    with np.load(path, allow_pickle=False) as z:
        if str(z["version"]) != VERSION or str(z["source_sha256"]) != SHA256[pop]:
            raise ValueError(f"Incompatible map cache {path}. Rebuild with snipar-maps prepare --force.")
        return z[f"bp{chrom}"], z[f"cm{chrom}"]


def prepare(directory, labels, archives=None, force=False):
    """Fetch public data only on this explicit preparation step."""
    pops = populations(labels)
    directory.mkdir(parents=True, exist_ok=True)
    refs = {n: reference(n) for n in CHROMS}
    for pop in pops:
        if (directory / f"{pop}.npz").is_file() and not force:
            load_population(directory, pop, 22)
            print(f"Using cached {pop}", flush=True)
            continue
        print(f"Preparing {pop} from the SHA256-verified stdpopsim GRCh38 map", flush=True)
        with tempfile.TemporaryDirectory(dir=directory) as tmp:
            filename = f"Pyrho{pop}_GRCh38.tar.gz"
            if archives is not None:
                archive = archives / filename
                if not archive.exists():
                    archive = archives / f"{pop}.tar.gz"
            else:
                archive = Path(tmp) / filename
                with urlopen(BASE + filename, timeout=120) as src, archive.open("wb") as dest:
                    shutil.copyfileobj(src, dest)
            _prepare_one(pop, archive, directory, refs)
    print(f"Ready for {len(pops)} populations in {directory}")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Prepare maps for SNIPar. No genotypes are read.")
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("prepare", help="Prepare Spence & Song GRCh38 maps from stdpopsim")
    build.add_argument(
        "--groups", nargs="+", default=["ALL"], help="Population or superpopulation codes (default ALL)"
    )
    build.add_argument(
        "--out",
        type=Path,
        default=cache_path(),
        help="Map directory, default $SNIPAR_MAP_DIR or ~/.cache/snipar",
    )
    build.add_argument(
        "--archives", type=Path, help="Use a directory of local archives for offline preparation"
    )
    build.add_argument("--force", action="store_true", help="Rebuild previously cached maps")
    export = commands.add_parser("export", help="Write the bundled GRCh38 reference map for one autosome")
    export.add_argument("--chrom", required=True, help="Chromosome, e.g. 1 or chr1")
    export.add_argument("--format", choices=["plink", "snipar"], default="plink")
    export.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.command == "prepare":
        prepare(args.out, args.groups, args.archives, args.force)
    else:
        export_reference(args.chrom, args.out, args.format)


if __name__ == "__main__":
    main()
