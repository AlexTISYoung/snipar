from numba import njit
from gzip import open as gzip_open
from itertools import chain
import numpy as np
from os import path
import snipar


def add_map_argument(parser):
    """Expose the same common genetic map option in each command."""
    parser.add_argument(
        "--map", metavar="FILE",
        help="Genetic map with pposition (bp) and gposition (cM) columns, or a "
             "four-column PLINK map (chromosome, marker, cM, bp). Use @ for the "
             "chromosome number. The bundled deCODE map assumes GRCh38 autosomes.",
    )


def chromosome_key(chrom):
    if chrom is None:
        return ""
    value = str(chrom).lower().removeprefix("chr").removesuffix(".0")
    return str(int(value)) if value.isdecimal() else value


class GeneticMap:
    """Interpolate the common map, reusing anchors across blocks and marker scans."""

    def __init__(self, filename=None, *, genome_build=None, warn=True):
        self.filename = filename
        self.genome_build = genome_build
        self.warn = warn
        self._anchors = {}

    def anchors(self, chrom):
        """Return the bp and cM vectors for a single chromosome."""
        from snipar.map_panel import reference, warn_default

        chrom = chromosome_key(chrom)
        if self.filename is not None:
            if "@" in str(self.filename) and not chrom:
                raise ValueError("Cannot expand @ in --map without a chromosome. "
                                 "Specify the chromosome or supply a single map filename.")
            filename = str(self.filename).replace("@", chrom)
            if filename not in self._anchors:
                self._anchors[filename] = _read_maps(filename)
            return _select_map(self._anchors[filename], chrom)
        if self.genome_build == "GRCh37":
            raise ValueError("GRCh37 requires an explicit --map or a populated BIM genetic map")
        if chrom not in self._anchors:
            self._anchors[chrom] = reference(chrom)
            if self.warn:
                warn_default()
                self.warn = False
        return self._anchors[chrom]

    def __call__(self, chrom, positions):
        bp, cm = self.anchors(chrom)
        positions = np.asarray(positions)
        output = np.interp(positions, bp, cm)
        _linear_endpoints(positions, output, bp, cm)
        return output


@njit
def pos_to_cM(pos, boundaries, cM_pos):
    indices = np.searchsorted(boundaries, pos, side="right") - 1
    output = np.full(pos.size, np.nan)
    for i in range(pos.size):
        if 0 <= indices[i] < cM_pos.size:
            output[i] = cM_pos[indices[i]]
    return output

def decode_map_from_pos(chrom, pos, *, extrapolate=False):
    decode_map_path = path.join(path.dirname(snipar.__file__), f'util_data/decode_map/chr_{chrom}.gz')
    map = np.loadtxt(decode_map_path, dtype=float, skiprows=1)
    boundaries = np.hstack((np.array(map[0, 0], dtype=np.int_),np.array(map[:, 1], dtype=np.int_)))
    output = pos_to_cM(pos, boundaries, map[:, 2])
    if extrapolate:
        _linear_endpoints(pos, output, map[:, 0], map[:, 2], right=boundaries[-1])
    return output


def _read_maps(mapfile):
    """Read one headered curve or a PLINK map grouped by chromosome."""
    opener = gzip_open if str(mapfile).endswith((".gz", ".bgz")) else open
    with opener(mapfile, "rt") as stream:
        first = next((line for line in stream if line.strip()), "")
        header = first.split()
        if "pposition" in header and "gposition" in header:
            bp, cm = np.loadtxt(stream, usecols=(header.index("pposition"), header.index("gposition")),
                                ndmin=2, unpack=True)
            return {None: _validate_anchors(np.ascontiguousarray(bp), np.ascontiguousarray(cm))}
        if len(header) != 4:
            raise ValueError("Map file must contain columns pposition and gposition "
                             "or four PLINK columns (chromosome, marker, cM, bp)")
        # PLINK .map files are headerless. Also accept a labelled export.
        if [field.lower() for field in header] not in (["chr", "snp", "cm", "bp"],
                                                       ["chrom", "id", "cm", "pos"]):
            stream = chain((first,), stream)
        data = np.loadtxt(stream, dtype=[("chrom", "U16"), ("cm", float), ("bp", float)],
                          usecols=(0, 2, 3), ndmin=1)
    if not data.size:
        raise ValueError("Map file must contain at least one position")
    labels, codes = np.unique(data["chrom"], return_inverse=True)
    keys = np.array([chromosome_key(label) for label in labels])
    chrom = keys[codes]
    result = {}
    for key in np.unique(keys):
        rows = data[chrom == key]
        order = np.argsort(rows["bp"])
        result[key] = _validate_anchors(rows["bp"][order], rows["cm"][order])
    return result


def _select_map(curves, chrom):
    if None in curves:
        return curves[None]
    if not chrom:
        if len(curves) == 1:
            return next(iter(curves.values()))
        raise ValueError("A chromosome is required for a multi-chromosome PLINK map")
    if chrom not in curves:
        raise ValueError(f"No genetic map for chromosome {chrom}")
    return curves[chrom]


def read_map_anchors(mapfile, chrom=None):
    """Read increasing physical anchors and nondecreasing cM, including plateaus."""
    return GeneticMap(mapfile).anchors(chrom)


def _validate_anchors(bp_pos, cm_pos):
    if not cm_pos.size:
        raise ValueError("Map file must contain at least one position")
    if not np.isfinite(cm_pos).all() or not np.isfinite(bp_pos).all():
        raise ValueError("Map cannot have non-finite positions")
    if bp_pos[0] < 0:
        raise ValueError("Map file cannot have negative physical positions")
    if (np.diff(bp_pos) <= 0).any():
        raise ValueError("Physical positions in the map must be strictly increasing")
    if cm_pos[0] < 0:
        raise ValueError("Map file cannot have negative values")
    if (np.diff(cm_pos) < 0).any():
        raise ValueError("Map not monotonic. Please make sure input is ordered correctly")
    if cm_pos[-1] > 5000:
        raise ValueError("Maximum value of map too large")

    return bp_pos, cm_pos


def get_map_positions(mapfile, gts, min_map_prop=0.5, *, extrapolate=False, chrom=None):
    """Interpolate cM positions, using all map anchors if min_map_prop is None."""
    bp_pos, cm_pos = read_map_anchors(mapfile, chrom)
    if min_map_prop is not None and cm_pos.size > 1 and cm_pos[0] == cm_pos[-1]:
        raise ValueError("Map file has no variation")
    if min_map_prop is None:
        output = np.interp(gts.pos, bp_pos, cm_pos)
        if extrapolate:
            _linear_endpoints(gts.pos, output, bp_pos, cm_pos)
        return output
    in_map = np.isin(gts.pos, bp_pos)
    prop_in_map = np.mean(in_map) if in_map.size else 0
    if prop_in_map < min_map_prop:
        raise ValueError(f"Only {100 * prop_in_map:.0f}% of SNPs have genetic positions in "
                         f"{mapfile}. Need at least {100 * min_map_prop:.0f}%")
    print(f"Found genetic map positions for {100 * prop_in_map:.0f}% of SNPs in {mapfile}")
    if prop_in_map < 1:
        print("Linearly interpolating genetic map for SNPs not in input map")
    # Retain interpolation between the common SNPs.
    shared_positions = np.unique(gts.pos[in_map])
    shared_cm = cm_pos[np.searchsorted(bp_pos, shared_positions)]
    output = np.interp(gts.pos, shared_positions, shared_cm)
    if extrapolate:
        _linear_endpoints(gts.pos, output, shared_positions, shared_cm)
    return output


def _linear_endpoints(positions, output, bp, cm, *, right=None):
    """Extend a map using the slopes of its first and last anchor intervals."""
    right = bp[-1] if right is None else right
    left_mask, right_mask = positions < bp[0], positions >= right
    if len(bp) == 1:
        output[left_mask | right_mask] = cm[0]
        return
    first_rate = (cm[1] - cm[0]) / (bp[1] - bp[0])
    last_rate = (cm[-1] - cm[-2]) / (bp[-1] - bp[-2])
    output[left_mask] = cm[0] + first_rate * (positions[left_mask] - bp[0])
    output[right_mask] = cm[-1] + last_rate * (positions[right_mask] - right)

def map_from_bed(bedfile, chrom):
    bimfile = bedfile.removesuffix(".bed")+'.bim'
    print('Attempting to read map from ' + bimfile)
    bim = np.loadtxt(bimfile, usecols=(1, 2, 3), dtype=str, ndmin=2)
    bim_map = np.array(bim[:,1],dtype=float)
    bim_pos = np.array(bim[:,2],dtype=int)
    # Check for NAs
    if not bim_map.size:
        raise ValueError('BIM file does not contain any SNPs')
    if np.all(bim_map == 0) or (bim_map.size > 1 and np.var(bim_map) == 0):
        print('Map information not found in bim file.')
        print('Using default map (decode sex averaged map on GRCh38 coordinates)')
        map = decode_map_from_pos(chrom, bim_pos)
        pc_mapped = str(round(100*(1-np.mean(np.isnan(map))),2))
        print('Found map positions for '+str(pc_mapped)+'% of SNPs')
    else:
        if not np.isfinite(bim_map).all():
            raise ValueError('Map cannot have non-finite positions')
        if np.min(bim_map) < 0:
            raise (ValueError('Map file cannot have negative values'))
        # Check ordering
        ordered_map = np.sort(bim_map)
        if np.array_equal(bim_map, ordered_map):
            pass
        else:
            raise (ValueError('Map not monotonic. Please make sure input is ordered correctly'))
        # Check scale
        if np.max(bim_map) > 500:
            raise (ValueError('Maximum value of map too large'))
        map = bim_map
        print('Read map from bim file')
    return bim[:,0], map
