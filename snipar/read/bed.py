from pathlib import Path
from contextlib import ExitStack
from numba import njit

import csv

import numpy as np
import pandas as pd
from bed_reader import open_bed
from pysnptools.snpreader import Bed
from snipar.markers import AUTOSOMES, CANONICAL, SNPBlock
from snipar.gtarray import gtarray
from snipar.utilities import make_id_dict
from snipar.read.variants import match_variants, observed_variant_indices, sibling_sample_indices


def _plink_table(path, usecols, *, chunksize=None):
    """Read space or tab separated PLINK metadata without coercing IDs or alleles."""
    return pd.read_csv(path, sep=r'\s+', header=None, usecols=usecols, dtype=str,
                       na_filter=False, chunksize=chunksize, quoting=csv.QUOTE_NONE)


def read_fam(path, usecols=None):
    """Read FAM columns by their zero-based PLINK column numbers."""
    return _plink_table(path, usecols)


def read_bim(path, usecols=None):
    """Keep the original cM field for callers requiring double precision."""
    return _plink_table(path, usecols)


def iter_bim(path):
    """Stream all six fields for large panels in the BED's physical row order."""
    with _plink_table(path, None, chunksize=16384) as chunks:
        for frame in chunks:
            if frame.shape[1] != 6 or (frame == "").any(axis=None):
                raise ValueError("invalid BIM line")
            yield from frame.itertuples(index=False, name=None)


def _read_iids(filename, decoder):
    """Load the IID column without retaining other local PLINK sample properties."""
    fam = Path(filename).with_suffix('.fam')
    if not fam.is_file() or fam.stat().st_size == 0:
        return decoder.iid
    column = read_fam(fam, usecols=[1])
    return column[1].to_numpy(dtype=str)


def _match_variants(gts_f, par_gts_f, bim, snp_ids=None, start=0, end=None):
    alleles = read_bim(bim, usecols=[4, 5]).to_numpy(dtype=str)
    return match_variants(gts_f.sid, gts_f.pos[:, 0].astype(int), gts_f.pos[:, 2].astype(int),
                          alleles, par_gts_f, snp_ids, start, end)


def match_observed_and_imputed_snps(gts_f, par_gts_f, bim, snp_ids=None, start=0, end=None):
    matched = _match_variants(gts_f, par_gts_f, bim, snp_ids, start, end)
    return matched.with_imputed_mask(par_gts_f['bim_values'].shape[0])


def get_snps(gts_f,bim,snp_ids=None, match=False):
    obs_sid = gts_f.sid
    obs_sid_index = observed_variant_indices(obs_sid, snp_ids, match)
    if not obs_sid_index.size:
        raise ValueError('No SNPs found in bed file')
    alleles = read_bim(bim, usecols=[4, 5]).to_numpy(dtype=str)[obs_sid_index]
    positions = gts_f.pos[obs_sid_index]
    return (positions[:, 0].astype(int), obs_sid[obs_sid_index], positions[:, 2].astype(int),
            alleles, obs_sid_index)


def get_gts_matrix_given_ped(ped, imp_fams, bedfile, par_gts_f=None ,snp_ids=None, ids=None, sib=False, sib_diff=False, parsum=False, start=0, end=None, include_unrel=False, robust=False, trios_sibs=False, match_snp_ids=False, verbose=False, print_sample_info = False, matched_variants=None):
    """Read one aligned BED/BGEN family design."""
    from snipar.read import prepare_gts_matrix

    with prepare_gts_matrix(
        ped=ped, imp_fams=imp_fams, bedfile=bedfile, par_gts_f=par_gts_f, ids=ids,
        sib=sib, sib_diff=sib_diff, parsum=parsum, include_unrel=include_unrel, robust=robust,
        trios_sibs=trios_sibs, verbose=verbose or print_sample_info, _split_pedigree=False,
    ) as reader:
        variants = matched_variants
        if variants is None:
            variants = reader.match_variants(snp_ids, match_snp_ids=match_snp_ids, start=start, end=end)
        return reader.read(variants)


def read_sibs_from_bed(bedfile,sibpairs):
    bed = Bed(bedfile, count_A1=True)
    ids = bed.iid
    id_dict = make_id_dict(ids, 1)
    sibindices = sibling_sample_indices(sibpairs, id_dict, 'BED')
    gts = bed[sibindices, :].read(dtype=np.float32).val
    return gtarray(garray=gts, ids=ids[sibindices, 1], sid=bed.sid, pos=bed.pos[:, 2].astype(int))


def read_PO_pairs_from_bed(ped,bedfile):
    # Read bed
    bed = Bed(bedfile, count_A1=True)
    ids = bed.iid
    id_dict = make_id_dict(ids, 1)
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
        raise(ValueError('No parent-offspring pairs in  '+str(bedfile)+' for genotype error probability estimation'))
    print(str(npair)+' parent-offspring pairs found in '+bedfile)
    if npair*bed.sid.shape[0] < 10**5:
        print('Warning: limited information for estimation of genotyping error probability.')
    ## Read genotypes
    all_ids = np.unique(np.hstack((opg_ped[:, 1],
                                   ped[father_genotyped, 2],
                                   ped[mother_genotyped, 3])))
    all_ids_indices = np.sort(np.array([id_dict[x] for x in all_ids]))
    gts = bed[all_ids_indices, :].read().val
    return gtarray(gts,ids = ids[all_ids_indices, 1], sid=bed.sid), opg_ped, npair


def _bfile(prefix, block_size, chromosomes=None):
    prefix = str(prefix).removesuffix(".bed")
    allowed = AUTOSOMES if chromosomes is None else set(map(str, chromosomes))
    samples = read_fam(prefix + ".fam", usecols=[1])[1].tolist()

    def stream():
        with open_bed(prefix + ".bed", count_A1=True) as bed:
            if bed.iid_count != len(samples):
                raise ValueError("BED/FAM sample counts differ")
            rows = []
            ix = []

            def get():
                c, ids, cm, pos, a1, a2 = zip(*rows)
                v = bed.read(index=(slice(None), np.asarray(ix)), dtype="float32", num_threads=1)
                return SNPBlock(
                    ids, c, np.asarray(pos, int), v.T, cm=np.asarray(cm, float), ref=a2, alt=a1
                )

            for j, (c, vid, cm, pos, a1, a2) in enumerate(iter_bim(prefix + ".bim")):
                c = c.removeprefix("chr")
                a1 = a1.upper()
                a2 = a2.upper()
                if c not in allowed or a1 not in CANONICAL or a2 not in CANONICAL or a1 == a2:
                    continue
                if vid in (".", ""):
                    vid = f"{c}:{pos}:{a2}:{a1}"
                rows.append((c, vid, cm, pos, a1, a2))
                ix.append(j)
                if len(rows) == block_size:
                    yield get()
                    rows = []
                    ix = []
            if rows:
                yield get()

    return samples, stream()


def bed_blocks(prefix, width, chromosomes):
    """Read one BED trio or an @ pattern as blocks of counted A1 calls."""
    prefix = str(prefix)
    paths = [prefix]
    if "@" in prefix:
        paths = [prefix.replace("@", str(c)) for c in chromosomes]
        paths = [p for p in paths if Path(p.removesuffix(".bed") + ".bed").is_file()]
        if not paths:
            raise ValueError(f"No BED files match {prefix}")
    samples, _ = _bfile(paths[0], width, chromosomes)

    def stream():
        for path in paths:
            ids, blocks = _bfile(path, width, chromosomes)
            if ids != samples:
                raise ValueError("BED files must have the same sample order")
            yield from blocks

    return samples, stream()


@njit(cache=True)
def _pack_bed(a, b, genotypes):
    genotypes[:] = 0
    for i in range(len(a)):
        # BED stores 00=A1/A1, 01=missing, 10=A1/A2, and 11=A2/A2.
        count = a[i] + b[i]
        encoded = 1 if count < 0 else count + (count > 0)
        genotypes[i // 4] |= encoded << (2 * (i % 4))


class BedWriter:
    def __init__(self, stack, prefix, samples, *, families=None, overwrite=False):
        mode = "wb" if overwrite else "xb"
        families = samples if families is None else families
        self.bed = stack.enter_context(Path(str(prefix) + '.bed').open(mode))
        self.bim = stack.enter_context(Path(str(prefix) + '.bim').open(mode))
        with Path(str(prefix) + '.fam').open(mode) as fam:
            fam.writelines(family + b' ' + sample + b' 0 0 0 -9\n' for family, sample in zip(families, samples, strict=True))
        self.bed.write(b'\x6c\x1b\x01')
        self.packed = np.empty((len(samples) + 3) // 4, dtype=np.uint8)

    def write(self, chrom, pos, sid, ref, alt, a, b, *, cm=b'0'):
        self.bim.write(b'\t'.join((chrom, sid, cm, str(pos).encode(), ref, alt)) + b'\n')
        _pack_bed(a, b, self.packed)
        self.bed.write(self.packed)


def write_bed_calls(prefix, dosage, samples, bim):
    """Write samples by markers, counting BIM allele 1. Preserve IDs and cM."""
    if dosage.shape != (len(samples), len(bim)):
        raise ValueError("Genotypes, samples and BIM dimensions differ")
    with ExitStack() as stack:
        writer = BedWriter(stack, prefix, [iid.encode() for iid in samples[:, 1]],
                           families=[fid.encode() for fid in samples[:, 0]], overwrite=True)
        for j, (chrom, sid, cm, bp, a1, a2) in enumerate(bim):
            d = dosage[:, j]
            # BedWriter accepts indices into the allele pair, with -1 for missing.
            a = np.where(d == 2, 0, 1).astype(np.int8)
            b = (d == 0).astype(np.int8)
            missing = ~np.isin(d, (0, 1, 2))
            a[missing] = b[missing] = -1
            writer.write(chrom.encode(), bp, sid.encode(), a1.encode(), a2.encode(), a, b, cm=cm.encode())
