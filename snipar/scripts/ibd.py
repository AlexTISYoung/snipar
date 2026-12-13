#!/usr/bin/env python
"""Infers identity-by-descent (IBD) segments shared between full-siblings.

The script requires observed sibling genotypes in BED, BGEN or VCF format, along with information
on the relations present in the dataset, which can be provided using a pedigree file or the results
of KING kinship inference along with age and sex information (from which a pedigree can be constructed).

**Usage**

    ``ibd.py --bed chr_@ --king king.kin0 --agesex agesex.txt --out chr_@ --threads 4 --ld_out``

Args:
@parser@

Results:
    IBD segments
        Physical transmissions shared from zero, one or two parents. Gzipped hard-call
        segments by chromosome, with optional per-marker state probabilities in HDF5.

    Genome-wide relatedness
        PropIBD averages the shared fraction of parental transmissions over genetic or physical
        distance. With --auto-hbd or --hbd, R counts all matches by descent on the diploid scale.
        Use --posterior for mask-specific GRDR estimates of ancestral sharing.
"""
import argparse
from numba import set_num_threads
from snipar.resources import available_cpus
from numba import config as numba_config
import snipar.ibd
from snipar import ibd_hbd_io, ibd_reference, sex_maps
import numpy as np
from snipar.errors import UninformativeParentOffspringError, estimate_genotyping_error_rate
from snipar.ibd_output import Relatedness
from snipar.utilities import get_parser_doc, parse_obsfiles
from snipar.pedigree import create_pedigree, get_sibpairs_from_king, get_sibpairs_from_ped
from snipar.numrange import parseNumRange, NumRangeAction
from snipar.genotype_cli import add_vcf_options, with_genotypes
parser = argparse.ArgumentParser()
parser.add_argument('--bgen',
                    type=str, help='Prefix of phased or unphased .bgen genotypes. Use @ to substitute chromosome numbers.')
parser.add_argument('--bed',
                    type=str,help='Address of the unphased genotypes in .bed format. If there is a @ in the address, @ is replaced by the chromosome numbers in the range of chr_range for each chromosome (chr_range is an optional parameters for this script).')
parser.add_argument('--chr_range',
                    type=parseNumRange,
                    nargs='*',
                    action=NumRangeAction,
                    help='number of the chromosomes to be imputed. Should be a series of ranges with x-y format or integers.', default=None)
parser.add_argument('--king',
                    type=str,
                    default = None,
                    help='Address of the king file')
parser.add_argument('--agesex',
                    type=str,
                    default=None,
                    help='Address of file with age and sex information')
parser.add_argument('--pedigree',
                    type=str,
                    default=None,
                    help='Address of pedigree file')
sex_maps.add_options(parser)
ibd_hbd_io.add_options(parser)
ibd_reference.add_options(parser)
parser.add_argument("--make-reference", action="store_true",
                    help="Prepare marker frequencies and LD weights from an independent panel instead of fitting IBD.")
parser.add_argument("--reference-keep", metavar="FILE",
                    help="For --make-reference, list unrelated reference IDs, one per line or FID IID.")
parser.add_argument('--map', type=str, help='SHAPEIT-format genetic map with pposition (bp) and gposition (cM) '
                                           'columns. SNIPar linearly extends the map at both ends.')
parser.add_argument('--out',
                    type=str,
                    default = 'ibd',
                    help="Output prefix for per-chromosome IBD segments. An @ in the prefix is replaced with the chromosome number.")
parser.add_argument('--p_error',type=float,help='Probability of genotyping error. By default, this is estimated from genotyped parent-offspring pairs.',default=None)
parser.add_argument('--min_length',type=float,help='Smooth segments with length less than min_length (cM)',
                    default=0.01)
parser.add_argument('--threads',type=int,help='Number of threads to use for IBD inference. Uses all available by default.',default=None)
parser.add_argument('--min_maf',type=float,help='Minimum minor allele frequency',default=0.01)
parser.add_argument('--max_missing', type=float,
                    help='Ignore SNPs with greater percent missing calls than max_missing (default 5)', default=5)
parser.add_argument('--max_error', type=float, help='Maximum per-SNP genotyping error probability', default=0.01)
parser.add_argument('--ibdmatrix',action='store_true',default=False,help='Output a matrix of SNP IBD states (in addition to segments file)')
parser.add_argument('--posterior', action='store_true',
                    help='Write marginal IBD0, IBD1, and IBD2 probabilities at retained SNPs to HDF5.')
model = parser.add_mutually_exclusive_group()
parser.add_argument('--joint', action='store_true',
                   help='Jointly infer IBD for complete sets of three or four genotyped siblings, using phase when available.')
model.add_argument('--phased-ibd', action='store_true',
                   help='Require phased VCF or BGEN. By default SNIPar uses phased IBD when the input supports it.')
model.add_argument('--unphased-ibd', action='store_true',
                   help='Use dosage IBD, including with phased input. Combine with --joint for joint dosage inference.')
parser.add_argument('--no-duohmm', action='store_true',
                    help='Run phased IBD without duoHMM parent-of-origin calls.')
parser.add_argument('--phase-switch-rate', type=float, default=.002,
                    help='Phase switch probability per retained heterozygote in phased IBD (default 0.002).')
parser.add_argument('--ld_out',action='store_true',default=False,help='Output LD scores of SNPs (used internally for weighting).')
parser.add_argument('--chrom',type=int,help='The chromosome of the input .bgen file. Helpful if inputting a single .bgen file without chromosome information.',default=None)
parser.add_argument('--batches',type=int,help='Number of batches to split the data (by sibpair) into for IBD inference. Useful for large datasets.',default=1)
add_vcf_options(parser, bgen_quality=True)
__doc__ = __doc__.replace("@parser@", get_parser_doc(parser))

def phase_mode(args):
    """True requires phase, False uses dosages, and None detects phase."""
    if getattr(args, 'unphased_ibd', False):
        return False
    return True if getattr(args, 'phased_ibd', False) else None


def _phased_with_duos(args):
    return (phase_mode(args) is not False and getattr(args, 'bed', None) is None
            and not getattr(args, 'no_duohmm', False))


def _load_relationships(args, *, allow_no_siblings=False, load_parental_origin=False):
    ped = None
    if args.pedigree is not None:
        print('Reading pedigree from '+str(args.pedigree))
        ped = np.loadtxt(args.pedigree, dtype=str, ndmin=2)
        if ped.size and tuple(ped[0, :4]) == ("FID", "IID", "FATHER_ID", "MOTHER_ID"):
            ped = ped[1:]
        if not ped.size:
            raise ValueError("No sibling pairs found")
        if ped.shape[1] < 4:
            raise(ValueError('Not enough columns in pedigree file'))
        elif ped.shape[1] > 4:
            print('Warning: pedigree file has more than 4 columns. The first four columns only will be used')
        # Remove rows with missing parents
        sibpairs, _ = get_sibpairs_from_ped(ped)
    elif args.king is not None:
        print('Reading relationships from '+str(args.king))
        sibpairs = get_sibpairs_from_king(args.king)
    else:
        raise(ValueError('Must provide either KING kinship file or pedigree'))
    if sibpairs is None or not len(sibpairs):
        if not allow_no_siblings:
            raise ValueError("No sibling pairs found")
        sibpairs = np.empty((0, 2), dtype=str)
    print(f"Found {len(sibpairs)} full sibling pairs")
    load_duos = _phased_with_duos(args) or load_parental_origin or getattr(args, 'hbd', False)
    if ped is None and (args.p_error is None and not allow_no_siblings
                        or load_duos and args.agesex is not None):
        if args.agesex is None:
            raise ValueError("Provide age and sex information (--agesex) with KING kinship "
                             "to estimate the genotyping error probability")
        print("Constructing pedigree from " + str(args.king) + " and " + str(args.agesex))
        ped = np.array(create_pedigree(args.king, args.agesex), dtype=str)
    return sibpairs, ped


def _vcf_samples(args, available_ids):
    if args.make_reference:
        return ibd_reference.reference_ids(args.reference_keep) or set(available_ids)
    sibpairs, ped = _load_relationships(args)
    available = set(sibpairs.flat)
    use_duos = ped is not None and (_phased_with_duos(args) or getattr(args, 'hbd', False))
    if args.p_error is None or use_duos:
        available.update(ped[:, 1:4].flat)
    available.intersection_update(available_ids)
    selected = set()
    for first, second in sibpairs:
        if first in available and second in available:
            selected.update((first, second))
    if not selected:
        raise ValueError("No genotyped sibling pairs found")
    if args.p_error is None:
        for child, father, mother in ped[:, 1:4]:
            if child in available:
                if father in available:
                    selected.update((child, father))
                if mother in available:
                    selected.update((child, mother))
    elif use_duos:
        siblings = selected.copy()
        for child, father, mother in ped[:, 1:4]:
            if child in siblings:
                selected.update(parent for parent in (father, mother) if parent != '0' and parent in available)
    # Preserve the original pair ordering and batch boundaries. Each batch
    # still tests sample availability as for a direct BED/BGEN invocation.
    args._vcf_relationships = sibpairs, ped
    return selected


def _pair_batches(sibpairs, count, *, joint_groups=()):
    batches = np.array_split(np.arange(len(sibpairs), dtype=np.intp), min(count, len(sibpairs)))
    if not joint_groups or len(batches) == 1:
        return batches

    assignments = np.repeat(np.arange(len(batches)), [len(batch) for batch in batches])
    for rows in joint_groups:
        assignments[rows] = assignments[rows[0]]
    boundaries = np.bincount(assignments, minlength=len(batches)).cumsum()[:-1]
    order = np.argsort(assignments, kind='stable')
    return [rows for rows in np.split(order, boundaries) if len(rows)]


def vcf_format(args):
    mode = phase_mode(args)
    return 'auto' if mode is None else 'phased' if mode else 'bed'


@with_genotypes(output=vcf_format, vcf_samples=_vcf_samples)
def main(args):
    """Run sibling IBD from command-line input options."""
    return run_prepared(args)


def input_files(args):
    """Resolve single-chromosome files from a prepared genotype prefix."""
    if (args.bed is None) == (args.bgen is None):
        raise ValueError('Provide exactly one observed genotype input')
    mode = phase_mode(args)
    if mode is True and args.bed is not None:
        raise ValueError('--phased-ibd requires phased VCF or phased BGEN genotypes')
    kind = 'bed' if args.bed is not None else 'bgen'
    prefix = str(args.bed if args.bed is not None else args.bgen).removesuffix('.' + kind)
    files, chroms = parse_obsfiles(prefix, kind, chromosomes=args.chr_range)
    if args.chrom is not None:
        if len(chroms) != 1:
            raise ValueError('--chrom requires one input chromosome')
        chroms[0] = args.chrom
    empty = [None for _ in chroms]
    return (files, empty, chroms) if kind == 'bed' else (empty, files, chroms)


def _calibration_files(sibpairs, bedfiles, bgenfiles, threads):
    """Skip IBD calibration for chromosomes without a complete sibling pair."""
    from snipar.observed import open_observed
    from snipar.read.family import IdIndex

    keep = []
    for i, (bed, bgen) in enumerate(zip(bedfiles, bgenfiles)):
        with open_observed(bed, bgen, num_threads=threads) as source:
            if (IdIndex(source.ids).lookup(sibpairs) >= 0).all(axis=1).any():
                keep.append(i)
    return keep


def run_prepared(args, *, all_parental_origin=False, allow_no_siblings=False, origin_only=False):
    """Run one or both analyses on already prepared BED/BGEN files.

    Each input chromosome reports its label and the paths produced, including
    when no siblings are genotyped and no IBD is computed.
    """
    # Set number of threads
    if args.threads is not None:
        num_threads = min(args.threads, numba_config.NUMBA_NUM_THREADS, available_cpus())
    else:
        num_threads = min(numba_config.NUMBA_NUM_THREADS, available_cpus())
    set_num_threads(num_threads)
    print('Number of threads: '+str(num_threads))

    bedfiles, bgenfiles, chroms = input_files(args)
    # Set parameters
    if args.batches < 1:
        raise ValueError("--batches must be positive")
    min_length = args.min_length

    if 0 <= args.min_maf <= 0.5:
        min_maf = args.min_maf
    else:
        raise(ValueError('Min MAF must be between 0 and 0.5'))

    if 0 <= args.max_missing <= 100:
        max_missing = args.max_missing
    else:
        raise(ValueError('Max missing % must be between 0 and 100'))

    if 0 <= args.max_error <= 1:
        max_error = args.max_error
    else:
        raise ValueError('Max error probability must be between 0 and 1')

    if getattr(args, 'make_reference', False):
        from snipar.observed import open_observed

        if (args.king or args.pedigree or args.ibd_reference
                or args.hbd or getattr(args, 'family_posteriors', False) or sex_maps.requested(args)):
            raise ValueError("Use --make-reference with an unrelated genotype panel and optional --reference-keep only")
        selected = ibd_reference.reference_ids(args.reference_keep)
        outputs = []
        for bed,bgen,chrom in zip(bedfiles,bgenfiles,chroms):
            with open_observed(bed,bgen,num_threads=num_threads) as source:
                outputs.append(ibd_reference.build_chromosome(
                    source, args.out, chrom, args.map, selected, min_maf, max_missing, args.genome_build,
                ))
        return outputs
    if getattr(args, 'reference_keep', None):
        raise ValueError("--reference-keep requires --make-reference")
    relationships = getattr(args, "_vcf_relationships", None)
    if relationships is None:
        relationships = _load_relationships(args, allow_no_siblings=allow_no_siblings or origin_only,
                                            load_parental_origin=all_parental_origin or origin_only)
    sibpairs, ped = relationships

    crossover_maps = sex_maps.from_args(args)
    hbd = ibd_hbd_io.options(args)
    if hbd is not None and hbd.get("adaptive") and args.batches > 1:
        members, n_edges = np.unique(sibpairs.ravel(), return_counts=True)
        hbd["screen_excluded"] = members[n_edges > 1]
    if hbd is not None and origin_only:
        raise ValueError('--hbd requires sibling IBD inference')
    error_prob = .001 if args.p_error is None else args.p_error
    if not 0 <= error_prob <= 1:
        raise ValueError("--p_error must be between 0 and 1")
    per_chrom = getattr(args, '_chromosome_relationships', None)
    error_probs = [None] * len(chroms)
    chrom_error = [error_prob] * len(chroms)
    if not origin_only and len(sibpairs) and args.p_error is None:
        print('No genotyping error probability provided. Will attempt to estimate from parent-offspring pairs.')
        indices = range(len(chroms))
        if allow_no_siblings and per_chrom is None:
            indices = _calibration_files(sibpairs, bedfiles, bgenfiles, num_threads)
        if per_chrom is not None:
            # Samples and thus qualifying pedigrees can differ across chromosomes.
            for i, chrom in enumerate(chroms):
                rows, local_pedigree = per_chrom[chrom]
                if not len(rows):
                    continue
                try:
                    chrom_error[i], estimates = estimate_genotyping_error_rate(
                        local_pedigree, bedfiles=[bedfiles[i]] if args.bed is not None else None,
                        bgenfiles=[bgenfiles[i]] if args.bgen is not None else None,
                        min_maf=min_maf, allow_missing=True,
                    )
                    if estimates is not None:
                        error_probs[i] = estimates[0]
                except UninformativeParentOffspringError:
                    print(f'Using genotyping error probability {error_prob:g} on chromosome {chrom}')
        elif indices and ped is not None:
            try:
                error_prob, estimates_by_chromosome = estimate_genotyping_error_rate(
                    ped, bedfiles=[bedfiles[i] for i in indices] if args.bed is not None else None,
                    bgenfiles=[bgenfiles[i] for i in indices] if args.bgen is not None else None,
                    min_maf=min_maf, allow_missing=True,
                )
            except UninformativeParentOffspringError:
                print(f'WARNING: Using genotyping error probability {error_prob:g} because no informative '
                      'parent-offspring genotypes are available. Supply --p_error to change it.')
            else:
                chrom_error = [error_prob] * len(chroms)
                if estimates_by_chromosome is not None:
                    for i, estimates in zip(indices, estimates_by_chromosome):
                        error_probs[i] = estimates
                print('Estimated mean genotyping error probability: '+str(round(error_prob, 6)))
                if error_prob > 0.01:
                    print('Warning: high genotyping error rate detected. Check pedigree and/or genotype data.')
        elif indices:
            print(f'Using genotyping error probability {error_prob:g}; no parent-offspring pedigree available')

    relatedness = Relatedness(sibpairs)
    phase = phase_mode(args)
    use_pedigree = (_phased_with_duos(args) or all_parental_origin or origin_only) and not getattr(args, 'no_duohmm', False)
    outputs = []
    for i, chrom in enumerate(chroms):
        joint = (getattr(args, 'joint', False) or hbd is not None) and not origin_only
        if per_chrom is not None:
            rows, ped = per_chrom[chrom]
            batches, eligible = [rows], None
        elif joint and args.batches > 1 and len(sibpairs):
            # Determine eligibility before partitioning the chromosome so an
            # incomplete/larger family cannot become a joint clique by a split.
            from snipar.ibd_joint import joint_pair_groups
            from snipar.observed import open_observed
            from snipar.read.family import IdIndex

            with open_observed(bedfiles[i], bgenfiles[i], num_threads=num_threads) as source:
                indexed = IdIndex(source.ids).lookup(sibpairs)
            present = np.flatnonzero((indexed >= 0).all(axis=1))
            groups = joint_pair_groups(indexed[present])
            eligible = np.zeros(len(sibpairs), dtype=bool)
            for edges in groups:
                eligible[present[edges]] = True
            batches = ([present[b] for b in _pair_batches(indexed[present], args.batches, joint_groups=groups)]
                       if len(present) else [present])
        else:
            eligible = None
            batches = (_pair_batches(sibpairs, args.batches) if len(sibpairs) and not origin_only
                       else [np.empty(0, dtype=np.intp)])
        for j, rows in enumerate(batches, 1):
            outprefix = args.out
            if args.batches > 1:
                print(f"Inferring IBD on batch {j} of {len(batches)}")
                outprefix += str(j)
            save = getattr(args, 'posterior', False) or getattr(args, 'family_posteriors', False)
            posterior = outprefix if save else None
            with relatedness.chromosome_batch(rows, posterior) as store:
                files = snipar.ibd.infer_ibd_chr(
                    sibpairs[rows], chrom_error[i], error_probs[i], outprefix, bedfile=bedfiles[i],
                    bgenfile=bgenfiles[i], chrom=None if chrom == 0 else int(chrom),
                    min_length=min_length, mapfile=args.map, ibdmatrix=args.ibdmatrix,
                    ld_out=args.ld_out, min_maf=min_maf, max_missing=max_missing,
                    max_error=max_error, num_threads=num_threads, posterior_callback=store,
                    reference_path=getattr(args,'ibd_reference', None),
                    crossover_maps=crossover_maps, genome_build=getattr(args, 'genome_build', None),
                    joint=joint, joint_pair_mask=None if eligible is None else eligible[rows],
                    phased_ibd=phase, phase_switch_rate=getattr(args, 'phase_switch_rate', .002),
                    hbd=hbd, hbd_pedigree=ped if hbd is not None else None,
                    pedigree=ped if use_pedigree else None, all_parental_origin=all_parental_origin,
                    allow_no_siblings=allow_no_siblings, origin_only=origin_only,
                )
            outputs.append(files)
    if relatedness.chromosomes.any():
        print(f'Wrote sibling relatedness to {relatedness.write(args.out)}')
    return outputs

if __name__ == "__main__":
    args=parser.parse_args()
    main(args)
