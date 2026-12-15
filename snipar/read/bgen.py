from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path
import struct
import zlib
from numba import njit
import sys

from snipar.markers import SNPBlock, CANONICAL

import numpy as np
from snipar.bgen_packed import PackedBgenSubset, subset_samples
from snipar.gtarray import gtarray
from snipar.utilities import make_id_dict, open_bgen

from snipar.read.variants import bgen_variant_ids, match_variants, observed_variant_indices, sibling_sample_indices


def _match_variants(gts_f, par_gts_f, snp_ids=None, start=0, end=None):
    sid, aliases = bgen_variant_ids(gts_f)
    alleles = np.array([x.split(',') for x in gts_f.allele_ids])
    return match_variants(sid, np.asarray(gts_f.chromosomes), np.asarray(gts_f.positions),
                          alleles, par_gts_f, snp_ids, start, end, aliases)


def match_observed_and_imputed_snps(gts_f, par_gts_f, snp_ids=None, start=0, end=None):
    matched = _match_variants(gts_f, par_gts_f, snp_ids, start, end)
    return matched.with_imputed_mask(par_gts_f['bim_values'].shape[0])


def get_snps(gts_f, snp_ids=None, match=False):
    """
    Used in get_gts_matrix_given_ped to match observed and imputed SNPs and return SNP information on shared SNPs.
    Removes SNPs that have duplicated SNP ids.
    in_obs_sid contains the SNPs in the imputed genotypes that are present in the observed SNPs
    obs_sid_index contains the index in the observed SNPs of the common SNPs
    """
    obs_sid, _ = bgen_variant_ids(gts_f)
    obs_sid_index = observed_variant_indices(obs_sid, snp_ids, match)
    if not obs_sid_index.size:
        raise ValueError('No SNPs found in bgen file')
    alleles = np.array([pair.split(',') for pair in np.asarray(gts_f.allele_ids)[obs_sid_index]])
    return (np.asarray(gts_f.chromosomes)[obs_sid_index], obs_sid[obs_sid_index],
            np.asarray(gts_f.positions)[obs_sid_index], alleles, obs_sid_index)


def _first_allele_dosage(reader, samples, variants, *, num_threads=None, order=None, phased_only=False):
    if hasattr(reader, 'read_dosage'):
        options = {'phased_only': True} if phased_only else {}
        return reader.read_dosage(samples, variants, order=order or 'F', **options)
    if hasattr(reader, '_vaddr'):
        samples, n_samples = _read_index(samples, len(reader.samples))
        variants, n_variants = _read_index(variants, len(reader._vaddr))
        result = np.empty((n_samples, n_variants), dtype=np.float32, order=order or 'F')

        def store(index, probabilities, phased, missing, selected):
            if phased_only and not phased:
                raise ValueError('Observed robust GWAS requires consistently phased BGEN or VCF genotypes')
            target = result[:, index]
            p_first = probabilities[selected, 0]
            if phased:
                np.add(p_first, probabilities[selected, 2], out=target)
            else:
                np.multiply(p_first, 2, out=target)
                np.add(target, probabilities[selected, 1], out=target)
            if missing is not None:
                target[missing[selected]] = np.nan

        _legacy_diploid(reader, samples, n_samples, variants, num_threads or 1, store)
        return result
    kwargs = {} if num_threads is None else {'num_threads': num_threads}
    if phased_only and not np.all(np.asarray(reader.phased)[variants]):
        raise ValueError('Observed robust GWAS requires consistently phased BGEN or VCF genotypes')
    probabilities = reader.read((samples, variants), np.float32, **kwargs)
    result = np.empty(probabilities.shape[:2], dtype=np.float32, order=order or 'F')
    if probabilities.shape[2] == 4:
        np.add(probabilities[:, :, 0], probabilities[:, :, 2], out=result)
    elif probabilities.shape[2] == 3:
        np.multiply(probabilities[:, :, 0], 2, out=result)
        np.add(result, probabilities[:, :, 1], out=result)
    else:
        raise ValueError('Expected diploid, biallelic BGEN genotypes')
    return result


def bgen_is_phased(reader, variant):
    if hasattr(reader, 'is_phased'):
        return bool(reader.is_phased(variant))
    return bool(reader.phased[variant])


def all_variants_phased(reader):
    """Check the phase of every retained record, stopping at the first unphased one."""
    if hasattr(reader, 'is_phased'):
        return reader.nvariants > 0 and all(reader.is_phased(i) for i in range(reader.nvariants))
    if getattr(reader, '_allow_complex', False) or not hasattr(reader, '_vaddr'):
        # A complex bgen-reader index stores the actual phase of every variant.
        flags = reader.phased
        return len(flags) > 0 and bool(np.all(flags))

    # A simple bgen-reader index spot-checks a few records and broadcasts
    # the first record's phase across the file. Inspect the genotype headers
    # at the retained offsets without allocating any sample probability arrays.
    from cbgen._ffi import ffi, lib

    offsets = reader._vaddr
    for offset in offsets:
        genotype = lib.bgen_file_open_genotype(reader._cbgen._bgen_file, int(offset))
        if genotype == ffi.NULL:
            raise ValueError(f'Could not open BGEN genotype at offset {offset}')
        try:
            if not lib.bgen_genotype_phased(genotype):
                return False
        finally:
            lib.bgen_genotype_close(genotype)
    return len(offsets) > 0


def read_diploid_probabilities(reader, samples, variants, phased, *, num_threads=1):
    """Read a hard-call tile and validate the genotype layout without scanning the file."""
    if hasattr(reader, 'is_phased'):
        return reader.read((samples, variants), np.float32, expected_phased=phased)
    if not hasattr(reader, '_vaddr'):
        return reader.read((samples, variants), np.float32)

    samples, n_samples = _read_index(samples, len(reader.samples))
    variants, n_variants = _read_index(variants, len(reader._vaddr))
    result = np.empty((n_samples, n_variants, 4 if phased else 3), dtype=np.float32, order='F')

    def store(index, probabilities, is_phased, missing, selected):
        if is_phased != phased:
            raise ValueError('BGEN hard calls require a consistently phased or unphased file')
        # Excluded samples may have higher ploidy and additional probability states.
        result[:, index, :] = probabilities[selected, :result.shape[2]]

    _legacy_diploid(reader, samples, n_samples, variants, num_threads, store)
    return result


def read_hard_calls(reader, samples, variants, phased, missing, *, num_threads=1):
    """Write BGEN hard calls directly to a compact sample-by-variant matrix."""
    samples, n_samples = _read_index(samples, len(reader.samples))
    variant_count = len(reader.rsids)
    variants, n_variants = _read_index(variants, variant_count)
    result = np.empty((n_samples, n_variants), dtype=np.int8, order='F')
    n_probabilities = 4 if phased else 3
    if hasattr(reader, '_vaddr'):
        def store(index, probabilities, is_phased, missing_mask, selected):
            if is_phased != phased:
                raise ValueError('BGEN hard calls require a consistently phased or unphased file')
            hard_calls(probabilities[selected, :n_probabilities], phased, missing, out=result[:, index])

        _legacy_diploid(reader, samples, n_samples, variants, num_threads, store)
        return result

    # Keep the native probability tiles and temporary masks small regardless
    # of how many variants the caller needs to retain in the hard-call matrix.
    if isinstance(variants, slice):
        variants = np.arange(*variants.indices(variant_count), dtype=np.intp)
    elif variants.dtype.kind == 'b':
        variants = np.flatnonzero(variants)
    tile = max(1, 16 * 1024**2 // (4 * n_probabilities * max(1, n_samples)))
    for start in range(0, n_variants, tile):
        stop = min(start + tile, n_variants)
        probabilities = read_diploid_probabilities(reader, samples, variants[start:stop], phased,
                                                   num_threads=num_threads)
        hard_calls(probabilities, phased, missing, out=result[:, start:stop])
        del probabilities
    return result


def _read_index(index, size):
    if index is None:
        return slice(None), size
    if isinstance(index, slice):
        return index, len(range(*index.indices(size)))
    index = np.atleast_1d(index)
    return index, np.count_nonzero(index) if index.dtype.kind == 'b' else len(index)


def _legacy_diploid(reader, samples, n_samples, variants, num_threads, store):
    """Validate selected variants during decode instead of decompressing a chromosome up front."""

    from cbgen import bgen_file

    offsets = reader._vaddr[variants]
    alleles = reader.nalleles[variants]
    if np.any(alleles != 2):
        raise ValueError('Expected diploid, biallelic BGEN genotypes')
    count = len(reader.samples)
    dense = n_samples > count // 4
    # Long reads can amortize a layout probe. One-bit calls from VCF
    # conversion decode efficiently even when most samples are used.
    selected = subset_samples(samples, count, n_samples, allow_dense=len(offsets) >= 16)
    all_selected = slice(None)

    def fill(start, stop):
        with ExitStack() as contexts:
            packed = None
            if selected is not None:
                stream = contexts.enter_context(open(reader._filepath, 'rb'))
                packed = PackedBgenSubset.from_stream(stream, count, selected, one_bit_only=dense)
            source = None
            for column in range(start, stop):
                offset = int(offsets[column])
                decoded = packed.read(offset) if packed is not None else None
                if decoded is not None:
                    probabilities, phased = decoded
                    store(column, probabilities, phased, None, all_selected)
                    continue
                if source is None:
                    source = contexts.enter_context(bgen_file(reader._filepath))
                genotype = source.read_genotype(offset, precision=32)
                if np.any(genotype.ploidy[samples] != 2):
                    raise ValueError('Expected diploid, biallelic BGEN genotypes')
                store(column, genotype.probability, genotype.phased, genotype.missing, samples)

    threads = min(num_threads, len(offsets))
    if threads == 1:
        fill(0, len(offsets))
    elif threads > 1:
        boundaries = np.linspace(0, len(offsets), threads + 1, dtype=int)
        with ThreadPoolExecutor(max_workers=threads) as pool:
            jobs = [pool.submit(fill, start, stop) for start, stop in zip(boundaries[:-1], boundaries[1:])]
            for job in jobs:
                job.result()


def hard_calls(probabilities, phased, missing, *, out=None):
    """Keep genotype calls only when their posterior exceeds 0.99."""
    if out is None:
        out = np.empty(probabilities.shape[:-1], dtype=np.int8, order='F')
    threshold = np.float32(.99)
    if phased:
        first = probabilities[..., 0] > threshold
        second = probabilities[..., 2] > threshold
        called = first | (probabilities[..., 1] > threshold)
        called &= second | (probabilities[..., 3] > threshold)
        out[:] = first
        out += second
        out[~called] = missing
    else:
        out.fill(missing)
        for state, dose in enumerate((2, 1, 0)):
            np.copyto(out, dose, where=probabilities[..., state] > threshold)
    return out


def get_gts_matrix_given_ped(ped, imp_fams, bgenfile, par_gts_f=None ,snp_ids=None, ids=None, sib=False, sib_diff=False, parsum=False, start=0, end=None, include_unrel=False, robust=False, trios_sibs=False, match_snp_ids=False, verbose=False, print_sample_info = False, matched_variants=None):
    """Read one aligned BED/BGEN family design."""
    from snipar.read import prepare_gts_matrix

    with prepare_gts_matrix(
        ped=ped, imp_fams=imp_fams, bgenfile=bgenfile, par_gts_f=par_gts_f, ids=ids,
        sib=sib, sib_diff=sib_diff, parsum=parsum, include_unrel=include_unrel, robust=robust,
        trios_sibs=trios_sibs, verbose=verbose or print_sample_info, _split_pedigree=False,
    ) as reader:
        variants = matched_variants
        if variants is None:
            variants = reader.match_variants(snp_ids, match_snp_ids=match_snp_ids, start=start, end=end)
        return reader.read(variants)


def read_sibs_from_bgen(bgenfile, sibpairs):
    with open_bgen(bgenfile, verbose=True) as bgen:
        ids = bgen.samples
        snp_ids, _ = bgen_variant_ids(bgen)
        sibindices = sibling_sample_indices(sibpairs, make_id_dict(ids), 'BGEN')
        selected_ids = ids[sibindices]
        snp_ids = snp_ids.copy()
        positions = np.array(bgen.positions)
        gts = _first_allele_dosage(bgen, sibindices, None)
    return gtarray(garray=gts, ids=selected_ids, sid=snp_ids, pos=positions)


def read_PO_pairs_from_bgen(ped,bgenfile):
    with open_bgen(bgenfile, verbose=False) as bgen:
        return _read_PO_pairs(ped, bgen, bgenfile)


def _read_PO_pairs(ped, bgen, bgenfile):
    ids = bgen.samples
    id_dict = make_id_dict(ids)
    # SNP IDs
    snp_ids, _ = bgen_variant_ids(bgen)
    ## Find parent-offspring pairs
    # genotyped individuals
    genotyped = np.array([x in id_dict for x in ped[:, 1]])
    ped = ped[genotyped, :]
    # with genotyped father
    father_genotyped = np.array([x in id_dict for x in ped[:, 2]])
    # with genotyped mother
    mother_genotyped = np.array([x in id_dict for x in ped[:, 3]])
    # either
    opg = np.logical_or(father_genotyped, mother_genotyped)
    opg_ped = ped[opg, :]
    # number of pairs
    npair = np.sum(father_genotyped) + np.sum(mother_genotyped)
    if npair == 0:
        raise(ValueError('No parent-offspring pairs in  '+str(bgenfile)+' for genotype error probability estimation'))
    print(f'{npair} parent-offspring pairs found in {bgenfile}')
    if npair*snp_ids.shape[0] < 10**5:
        print('Warning: limited information for estimation of genotyping error probability.')
    ## Read genotypes
    all_ids = np.unique(np.hstack((opg_ped[:, 1],
                                   ped[father_genotyped, 2],
                                   ped[mother_genotyped, 3])))
    all_ids_indices = np.sort(np.array([id_dict[x] for x in all_ids]))
    gts = _first_allele_dosage(bgen, all_ids_indices, None)
    return gtarray(gts, ids=ids[all_ids_indices], sid=snp_ids.copy()), opg_ped, npair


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


def autosome(label):
    c = str(label).removeprefix("chr").lstrip("0")
    return c if c.isdecimal() and len(c) <= 2 and 1 <= int(c) <= 22 else None


def read_phased_calls(reader, rows, variants):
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
    paths = _paths(specs, chromosomes)
    allowed = set(map(str, chromosomes))
    with open_bgen(str(paths[0][0])) as reader:
        roster = _samples(reader)
    samples = roster if keep is None else list(keep)
    if not samples or len(samples) != len(set(samples)):
        raise ValueError("Expected nonempty, distinct selected BGEN IDs")
    requested = autosome(chrom) if chrom is not None else None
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
                    from snipar.imputation.duo_transmit import prepare_duo_transmissions

                    # HMM uses every biallelic flank, before the GRDR site filters.
                    # Use raw sample and variant indices, even after reordering.
                    children = [lookup[k] for k, _ in duos]
                    parents = [lookup[p] for _, p in duos]
                    markers = np.fromiter((autosome(c) in allowed for c in columns[0]), bool)
                    selected = np.flatnonzero(markers)
                    present = {autosome(c) for c in np.unique(np.asarray(columns[0])[selected])}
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
                    d, h = read_phased_calls(reader, rows, ix)
                    transmitted = None
                    if transmissions is not None:
                        # Robust GWAS counts the first allele, GRDR the second.
                        first = transmissions.read(ix).T
                        transmitted = np.where(np.isfinite(first), 1 - first, -1).astype(np.int8)
                    return SNPBlock(vid, c, bp, d, h, ref=ref, alt=alt, transmitted=transmitted)

                for j, (c, bp, alleles, ident) in enumerate(zip(*columns, strict=True)):
                    c = autosome(c)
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


PARENTAL_ORDER = b'SNIPar haplotype order: paternal|maternal'


def paternal_first(path):
    """Check the layout-2 header declaration without reading genotype blocks."""
    with Path(path).open('rb') as file:
        header = file.read(20)
        return (len(header) == 20 and header[16:20] == b'bgen'
                and struct.unpack('<I', header[4:8])[0] == 20 + len(PARENTAL_ORDER)
                and file.read(len(PARENTAL_ORDER)) == PARENTAL_ORDER)


@njit(cache=True)
def _pack_phased(a, b, ploidy, probabilities):
    probabilities[:] = 0
    for i in range(len(a)):
        ploidy[i] = 130 if a[i] < 0 else 2
        # One bit for the first-allele probability on each haplotype.
        # BGEN implicitly stores the complementary probabilities.
        encoded = (a[i] == 0) + 2 * (b[i] == 0)
        probabilities[i // 4] |= encoded << (2 * (i % 4))


def _string16(value):
    if len(value) > 65535:
        raise ValueError('VCF identifier is too long for BGEN')
    return struct.pack('<H', len(value)) + value


class PhasedWriter:
    """Write BGEN layout 2 with zlib and lossless one-bit hard calls."""

    def __init__(self, stack, prefix, samples, *, header_data=b''):
        self.file = stack.enter_context(prefix.with_suffix('.bgen').open('xb'))
        if samples[0] == b'sample_0':
            # The existing BGEN readers interpret this ID as a placeholder.
            with prefix.with_suffix('.sample').open('xb') as sample_file:
                sample_file.write(b'ID_1 ID_2 missing\n0 0 0\n')
                sample_file.writelines(sample + b' ' + sample + b' 0\n' for sample in samples)
        samples_size = 8 + sum(2 + len(sample) for sample in samples)
        header_size = 20 + len(header_data)
        self.file.write(struct.pack('<4I4s', header_size + samples_size, header_size, 0, len(samples), b'bgen'))
        self.file.write(header_data)
        self.file.write(struct.pack('<3I', (1 << 31) | (2 << 2) | 1, samples_size, len(samples)))
        self.file.writelines(_string16(sample) for sample in samples)
        self.raw = np.empty(10 + len(samples) + (len(samples) + 3) // 4, dtype=np.uint8)
        self.raw[:8] = np.frombuffer(struct.pack('<IHBB', len(samples), 2, 2, 2), dtype=np.uint8)
        self.ploidy = self.raw[8:8 + len(samples)]
        self.raw[8 + len(samples):10 + len(samples)] = 1  # phased, bits per probability
        self.packed = self.raw[10 + len(samples):]
        self.count = 0

    def write(self, chrom, pos, sid, ref, alt, a, b):
        _pack_phased(a, b, self.ploidy, self.packed)
        compressed = zlib.compress(self.raw, level=1)
        self.file.write(b''.join((_string16(sid), _string16(sid), _string16(chrom),
                                  struct.pack('<IHI', pos, 2, len(ref)), ref,
                                  struct.pack('<I', len(alt)), alt,
                                  struct.pack('<II', len(compressed) + 4, len(self.raw)), compressed)))
        self.count += 1

    def finish(self):
        self.file.seek(8)
        self.file.write(struct.pack('<I', self.count))


def all_bgen_phased(files):
    """Check whether every BGEN input supplies phase for the family designs."""
    for file in files:
        with open_bgen(file) as reader:
            if not all_variants_phased(reader):
                return False
    return True



def infer_chromosome(filename):
    """Read a single BGEN chromosome when an output pattern needs a label."""
    with open_bgen(filename) as data:
        labels = np.unique(data.chromosomes)
    label = str(labels[0]).lower().removeprefix('chr') if len(labels) == 1 else ''
    if not label.isdigit():
        raise ValueError('Specify one --chr_range for a single BGEN with missing or ambiguous chromosome labels')
    return int(label)
