"""Label- or proportion-specific crossover maps with one common reporting scale."""
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from .map import get_map_positions
from . import map_panel


def add_options(parser):
    parser.add_argument(
        "--genome-build",
        choices=("GRCh37", "GRCh38"),
        help="With GRCh37 supply a matching --map or populated BIM. The bundled map uses GRCh38.",
    )
    parser.add_argument(
        "--ancestry",
        "--ancestry-labels",
        metavar="FILE",
        help="IID ancestry (26 population or 5 superpopulation codes), or IID then map proportions. "
        "Applies to crossover inference, keeping reported cM on the common map.",
    )
    parser.add_argument(
        "--ancestry-maps",
        metavar="PATH",
        help="Directory from snipar-maps prepare, or a two-column 'ancestry map' manifest. "
        "Use @ for chromosome numbers in SHAPEIT map paths.",
    )


def _table(filename):
    from gzip import open as gzip_open

    opener = gzip_open if str(filename).endswith(".gz") else open
    with opener(filename, "rt", encoding="utf-8") as src:
        for number, line in enumerate(src, 1):
            if line.strip() and not line.lstrip().startswith("#"):
                yield number, line.split()


def _mixture(items):
    weights = defaultdict(float)
    for code, value in items:
        if not np.isfinite(value) or value < 0:
            raise ValueError("Ancestry proportions must be nonnegative and finite")
        if value:
            weights[code] += value
    total = sum(weights.values())
    if total <= 0 or not np.isfinite(total):
        raise ValueError("Each ancestry row must have positive total weight")
    return tuple((code, weight / total) for code, weight in sorted(weights.items()))


def _mean(mixtures):
    mixtures = tuple(m for m in mixtures if m)
    if not mixtures:
        return None
    if all(x == mixtures[0] for x in mixtures):
        return mixtures[0]
    return _mixture(part for m in sorted(mixtures) for part in m)


def read_labels(filename):
    lines = _table(filename)
    _, header = next(lines, (0, []))
    header = [v.upper() for v in header]
    start = int(header[:1] == ["FID"])
    if (
        len(header) < start + 2
        or header[start] not in ("IID", "ID", "SAMPLEID", "SAMPLE")
        or len(set(header)) != len(header)
    ):
        raise ValueError(
            "Use columns IID ancestry, or IID followed by distinct ancestry proportion columns"
        )
    columns = header[start + 1 :]
    categorical = len(columns) == 1 and columns[0] in (
        "ANCESTRY",
        "POP",
        "POPULATION",
        "SUPER_POP",
        "SUPERPOP",
        "SUPERPOPULATION",
        "SUPER_POPULATION",
    )
    labels = {}
    for n, fields in lines:
        if len(fields) != len(header):
            raise ValueError(f"Wrong number of ancestry fields on line {n}")
        person = fields[start]
        if person in labels or person in ("0", "."):
            raise ValueError(f"Invalid or duplicate ancestry ID on line {n}")
        if categorical:
            labels[person] = ((fields[-1].upper(), 1.0),)
        else:
            labels[person] = _mixture(zip(columns, map(float, fields[start + 1 :])))
    if not labels:
        raise ValueError("No ancestry labels found")
    return labels


def _custom_paths(manifest):
    paths = {}
    lines = _table(manifest)
    _, header = next(lines, (0, []))
    if [c.lower() for c in header] != ["ancestry", "map"]:
        raise ValueError("Custom --ancestry-maps manifest requires 'ancestry map' columns")
    for n, fields in lines:
        if len(fields) != 2 or fields[0].upper() in paths or fields[0].upper() == "DEFAULT":
            raise ValueError(f"Invalid or duplicate ancestry map on line {n}")
        paths[fields[0].upper()] = manifest.parent / Path(fields[1]).expanduser()
    return paths


def _as_id(x):
    return x.decode() if isinstance(x, bytes) else str(x)


class AncestryMaps:
    """Resolve each parental side once. A missing parent uses the sibship mean."""

    def __init__(self, filename, directory=None, *, build=None, pedigree=None):
        self.directory = map_panel.cache_path() if directory is None else Path(directory).expanduser()
        self.custom = _custom_paths(self.directory) if self.directory.is_file() else None
        if self.custom is None and build == "GRCh37":
            raise ValueError(
                "1000 Genomes pyrho maps here are GRCh38. Supply a GRCh37 --ancestry-maps manifest."
            )
        self.labels = read_labels(filename)
        codes = set(k for mixture in self.labels.values() for k, _ in mixture) - {"DEFAULT"}
        available = (
            set(self.custom) if self.custom is not None else set(map_panel.GROUPS) | set(map_panel.SHA256)
        )
        if codes - available:
            raise ValueError("Unknown ancestry map codes: " + ", ".join(sorted(codes - available)))
        self.parents = {}
        self.mean = {}
        if pedigree is not None:
            by_parents = defaultdict(list)
            for fid, child, dad, mom in pedigree[:, :4]:
                if child in self.parents:
                    raise ValueError("Duplicate child in ancestry pedigree")
                # Never pool founders or distinct families with missing parent IDs.
                family = (
                    (dad, mom) if "0" not in (dad, mom) else (dad, mom, fid if (dad != mom) else child)
                )
                self.parents[child] = family
                by_parents[family].append(self.labels.get(child))
            self.mean = {k: _mean(v) for k, v in by_parents.items()}
        print(
            f"Ancestry transition maps for {len(self.labels)} labelled individuals: "
            f"{', '.join(sorted(codes)) or 'DEFAULT'}. All lengths use the common reporting map."
        )

    def family(self, ids):
        ids = tuple(_as_id(who) for who in ids)
        families = {self.parents[who] for who in ids if who in self.parents}
        if len(families) > 1:
            raise ValueError("Full siblings have incompatible parents in the ancestry pedigree")
        key = next(iter(families), ("0", "0"))
        fallback = self.mean.get(key) or _mean(self.labels.get(who) for who in ids)
        sides = tuple(self.labels.get(parent) or fallback for parent in key[:2])
        if not all(sides):
            raise ValueError(
                "Missing ancestry for a transmitting side. Supply parental labels or at least "
                "one labelled sibling in every family. DEFAULT explicitly uses the common map."
            )
        return sides

    def duo(self, parent, child):
        label = (
            self.labels.get(_as_id(parent))
            or self.labels.get(_as_id(child))
            or self.mean.get(self.parents.get(_as_id(child)))
        )
        if not label:
            raise ValueError(
                "Missing ancestry for both members of a parent-child pair. Use DEFAULT to opt out."
            )
        return label

    def grid(self, chrom, ids, positions, common):
        return TransitionGrid(self, chrom, ids, positions, common)


class TransitionGrid:
    """Interpolate each distinct label once. Never store an individual-by-marker matrix."""

    def __init__(self, plan, chrom, ids, positions, common):
        self.plan = plan
        self.chrom = str(chrom).removeprefix("chr")
        self.ids = np.asarray(ids)
        self.bp = np.asarray(positions)
        self.maps = {"DEFAULT": np.asarray(common, dtype=np.float64)}

    def prepare(self, keys):
        # Called before threaded inference, including for large continuous mixtures.
        codes = {code for key in keys for code, _ in key}
        for code in sorted(codes - self.maps.keys()):
            if self.plan.custom is not None:
                filename = str(self.plan.custom[code]).replace("@", self.chrom)
                cm = get_map_positions(
                    filename, SimpleNamespace(pos=self.bp), min_map_prop=None, extrapolate=True
                )
            else:
                cm = np.zeros(len(self.bp))
                members = map_panel.GROUPS.get(code, (code,))
                for pop in members:
                    bp, v = map_panel.load_population(self.plan.directory, pop, self.chrom)
                    current = np.interp(self.bp, bp, v)
                    # The optional panel is calibrated on deCODE support. Preserve
                    # common map increments beyond either end without a level jump.
                    outside = (self.bp < bp[0]) | (self.bp > bp[-1])
                    if outside.any():
                        ref = self.maps["DEFAULT"]
                        left = np.searchsorted(self.bp, bp[0], side="left")
                        right = np.searchsorted(self.bp, bp[-1], side="right")
                        if left >= right:
                            raise ValueError("Markers fall outside the GRCh38 population maps")
                        current[:left] = current[left] + (ref[:left] - ref[left])
                        if right < len(ref):
                            current[right:] = current[right - 1] + (ref[right:] - ref[right - 1])
                    cm += current / len(members)
            if not np.isfinite(cm).all() or np.any(np.diff(cm) < 0):
                raise ValueError(f"Invalid transition map for {code} on chromosome {self.chrom}")
            self.maps[code] = cm

    def coordinates(self, key):
        if len(key) == 1:
            return self.maps[key[0][0]]
        return sum(self.maps[name] * weight for name, weight in key)

    def parents(self, rows):
        return self.plan.family(self.ids[rows])

    def averaged(self, rows):
        return _mean(self.parents(rows))

    def duo_keys(self, pairs):
        return [self.plan.duo(self.ids[p], self.ids[k]) for p, k in pairs]


def from_args(args, pedigree):
    source = getattr(args, "ancestry", None)
    paths = getattr(args, "ancestry_maps", None)
    if not source:
        if paths:
            raise ValueError("--ancestry-maps requires --ancestry")
        return None
    return AncestryMaps(source, paths, build=getattr(args, "genome_build", None), pedigree=pedigree)
