"""Marker blocks shared by the VCF, PLINK and BGEN readers."""

from dataclasses import dataclass

AUTOSOMES = frozenset(str(c) for c in range(1, 23))
CANONICAL = frozenset("ACGT")


@dataclass
class SNPBlock:
    """Direct allelic dosages, markers by samples, coded 0, 1, 2; NaN or -1 = missing.

    Optional haplotypes have shape (markers, samples, 2) in dosage allele
    coding. Optional transmission_hap has shape (markers, samples), with
    0/1 indexing the child's directly phased copy from its sole typed parent
    and -1 indicating an unsupported parental origin. The origin support
    is derived from family information before the trait fit. Alternatively
    transmitted contains second-allele counts in one_parent_children order,
    with -1 at unsupported markers.
    """

    variant_ids: object
    chrom: object
    pos: object
    dosage: object
    haplotypes: object = None
    transmission_hap: object = None
    cm: object = None
    ref: object = None
    alt: object = None
    transmitted: object = None


def variant_rows(chrom, snp_ids, positions, alleles):
    """Build HDF5 variant metadata in CHR, SNP, BP, A1, A2 order (no cM)."""
    import numpy as np
    from snipar.utilities import encode_str_array

    return encode_str_array(np.column_stack((chrom, snp_ids, positions, alleles)))
