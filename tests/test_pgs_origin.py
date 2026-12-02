"""Paternal and maternal PGSs from inferred or explicitly ordered haplotypes."""

from contextlib import ExitStack

import numpy as np
import pytest
from bed_reader import to_bed

from snipar.observed import open_observed
from snipar.pgs_origin import score_parental_haplotypes, validate_paternal_maternal_input
from snipar.scripts import family
from snipar.utilities import open_bgen
from snipar.vcf import _PhasedWriter, _string16, convert_vcf


def _write_bgen(genotype, chromosomes):
    samples = (b'child', b'dad', b'mom', b'maternal-only', b'no-parent')
    with ExitStack() as stack:
        writer = _PhasedWriter(stack, genotype, samples)
        for chrom in chromosomes:
            for i in range(40):
                # Change the input slot of the REF copy within each chromosome.
                # The weighted SNPs have an uninformative heterozygous father.
                a, b = (1, 0) if (i >= 20) != (chrom == 2) else (0, 1)
                dad = 0 if i % 4 == 0 else 1
                writer.write(str(chrom).encode(), 100 + i, f's{chrom}_{i}'.encode(), b'A', b'G',
                             np.array([a, 0, 1, a, 0], dtype=np.int8),
                             np.array([b, dad, 1, b, 1], dtype=np.int8))
        writer.finish()


@pytest.fixture
def genotype_fixture(tmp_path):
    genotype = tmp_path / 'genotypes.bgen'
    _write_bgen(genotype, (1, 2))
    pedigree = tmp_path / 'pedigree.txt'
    pedigree.write_text('FID IID FATHER_ID MOTHER_ID\nf child dad mom\n'
                        'g maternal-only 0 mom\nh no-parent 0 0\n')
    return genotype, pedigree


_CHILDREN = [0, 3, 4]
_PARENTS = [[1, 2], [-1, 2], [-1, -1]]
_MARKERS = [17, 21, 23, 50, 61]
_WEIGHTS = [1., 2., -3., 5., 8.]
_MEANS = np.ones(len(_WEIGHTS))


def test_haplotype_scores_infer_across_blocks_and_chromosomes(genotype_fixture):
    genotype, _ = genotype_fixture
    with open_observed(bgenfile=genotype) as source:
        whole = score_parental_haplotypes(source, _CHILDREN, _PARENTS, _MARKERS, _WEIGHTS, _MEANS)
        blocks = score_parental_haplotypes(source, _CHILDREN, _PARENTS, _MARKERS, _WEIGHTS, _MEANS,
                                          batch_size=7)
    np.testing.assert_array_equal(blocks, whole)
    np.testing.assert_array_equal(whole, [[6.5, -6.5], [6.5, -6.5], [np.nan, np.nan]])


@pytest.mark.parametrize('extension', ['.bgen', '.vcf.gz'])
def test_haplotype_scores_reuse_family_exports(genotype_fixture, tmp_path, extension):
    genotype, pedigree = genotype_fixture
    chromosome = tmp_path / 'chromosome2.bgen'
    _write_bgen(chromosome, (2,))
    # The score program may use the BGEN SNPID while family.py exports the rsID.
    original = genotype.read_bytes()
    rsid = _string16(b's2_21')
    assert rsid + rsid in original
    genotype.write_bytes(original.replace(rsid + rsid, _string16(b'x2_21') + rsid, 1))
    label = tmp_path / ('origin_2' + extension)
    args = ['--bgen', str(chromosome), '--pedigree', str(pedigree), '--chrom', '2',
            '--threads', '1', '--out', str(tmp_path / 'family'), '--parent-origin-out', str(label)]
    family.main(family.parser.parse_args(args))
    validate_paternal_maternal_input(label)
    with pytest.raises(ValueError, match='declare paternal'):
        validate_paternal_maternal_input(genotype)
    if extension == '.vcf.gz':
        converted = convert_vcf(label, tmp_path / 'labeled', output='phased')
        label = converted.bgen + '.bgen'
    with open_observed(bgenfile=genotype) as source, open_bgen(label) as labeled:
        assert source.sid[_MARKERS[-1]] == 'x2_21'
        got = score_parental_haplotypes(source, _CHILDREN, _PARENTS, _MARKERS, _WEIGHTS, _MEANS,
                                        labeled_bgen=labeled, batch_size=3)
        if extension == '.bgen':
            bed = tmp_path / 'reverse.bed'
            dosage = source.read(np.arange(len(source.ids)), np.arange(len(source.sid)))
            to_bed(bed, 2 - dosage, properties={
                'iid': source.ids, 'sid': source.reader.rsids, 'chromosome': source.reader.chromosomes,
                'bp_position': source.reader.positions, 'allele_1': ['G'] * len(source.sid),
                'allele_2': ['A'] * len(source.sid),
            })
            with open_observed(bedfile=bed) as bed_source:
                reversed_alleles = score_parental_haplotypes(
                    bed_source, _CHILDREN, _PARENTS, _MARKERS, -np.asarray(_WEIGHTS), _MEANS,
                    labeled_bgen=labeled, batch_size=3,
                )
            np.testing.assert_array_equal(reversed_alleles, got)
    np.testing.assert_array_equal(got, [[6.5, -6.5], [6.5, -6.5], [np.nan, np.nan]])


def test_known_incompatible_parent_alleles_cannot_contribute_to_haplotype_pgs(tmp_path):
    genotype = tmp_path / 'incompatible.bgen'
    with ExitStack() as stack:
        writer = _PhasedWriter(stack, genotype, [b'child', b'father'])
        writer.write(b'1', 100, b'rs1', b'A', b'T', np.array([1, 0]), np.array([1, 0]))
        writer.finish()
    with open_observed(bgenfile=genotype) as source:
        got = score_parental_haplotypes(source, [0], [[1, -1]], [0], [1.], [1.])
    np.testing.assert_array_equal(got, [[np.nan, np.nan]])
