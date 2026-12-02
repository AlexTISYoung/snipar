from contextlib import ExitStack
import pickle

import numpy as np
import pytest

from snipar.imputation.duo_transmit import prepare_duo_transmissions
from snipar.imputation.duohmm import call_parental_origin
from snipar.vcf import _PhasedWriter


def test_real_bgen_transmissions_use_chromosome_context_and_first_allele(tmp_path):
    filename = tmp_path / 'duos.bgen'
    rng = np.random.default_rng(4)
    children, parents = np.arange(0, 10, 2), np.arange(1, 10, 2)
    expected = []
    with ExitStack() as stack:
        writer = _PhasedWriter(stack, filename, [f'i{i}'.encode() for i in range(12)])
        # Interleave chromosomes and scramble physical order in the source.
        for raw, marker in enumerate(rng.permutation(60)):
            chromosome, index = divmod(marker, 30)
            inherited = ((np.arange(5) + index) % 2).astype(np.int8)
            a, b = np.zeros(12, dtype=np.int8), np.ones(12, dtype=np.int8)
            a[children] = inherited
            b[children] = 1 - inherited
            a[parents] = inherited
            # Only markers outside the tested panel anchor the origin. No
            # anchors exist on the second chromosome.
            target = index in (9, 10, 11, 12)
            b[parents] = 1 - inherited if chromosome or target else inherited
            writer.write(f'chr{chromosome + 1}'.encode(), (index + 1) * 100, f's{raw}'.encode(),
                         b'A', b'G', a, b)
            if target:
                # The VCF writer takes allele indices (0=REF). GWAS counts REF.
                truth = np.full(5, np.nan) if chromosome else 1 - inherited
                expected.append((raw, truth))
        writer.finish()
    markers = np.array([x[0] for x in expected])
    truth = np.stack([x[1] for x in expected], axis=1)
    for chrom in (1, 2):
        # Extrapolation extends to negative cM below the first anchor.
        (tmp_path / f'map{chrom}').write_text('pposition gposition\n500 0\n1500 0.001\n')
    for width, both in ((3, True), (200, False)):
        with prepare_duo_transmissions(filename, children, parents, markers[::-1],
                                       mapfile=tmp_path / 'map@', batch_size=width, threads=2,
                                       chromosome_fallback='9', both=both) as result:
            worker = pickle.loads(pickle.dumps(result))
            np.testing.assert_array_equal(worker.read(markers), truth)
            np.testing.assert_array_equal(worker.read(markers[[4, 1, 4]], [4, 2, 0]),
                                          truth[[4, 2, 0]][:, [4, 1, 4]])
            if both:
                np.testing.assert_array_equal(worker.read(markers, other_parent=True), 1 - truth)
            assert result.path.stat().st_size == markers.nbytes + len(markers) * (3 if both else 2)
            with pytest.raises(ValueError, match='Variant was not prepared'):
                worker.read([62])
        assert not result.path.exists()


def test_transmission_hard_call_rules_and_sample_subsetting():
    class Reader:
        samples = np.arange(10)
        positions = np.arange(57)
        chromosomes = np.ones(57)
        nalleles = np.full(57, 2)

        def read(self, index, dtype):
            samples, variants = index
            np.testing.assert_array_equal(samples, [3, 8])
            # First-allele probabilities on both haplotypes. Each row
            # represents one SNP in the child (sample 3) and parent (sample 8).
            child = [[0, 1], [1, 1], [0, 0], [1, 1], [1, 0], [np.nan, 0], [1, 1]]
            parent = [[0, 0], [0, 1], [1, 1], [1, np.nan], [.99, 0], [1, 1], [1, 1]]
            child = [[0, 1]] * 25 + child + [[0, 1]] * 25
            parent = [[0, 0]] * 25 + parent + [[0, 0]] * 25
            phased = np.asarray([child, parent], dtype=dtype)[:, variants]
            probs = np.empty((*phased.shape[:2], 4), dtype=dtype)
            probs[:, :, ::2] = phased
            probs[:, :, 1::2] = 1 - phased
            return probs

    targets = np.arange(25, 32)
    with prepare_duo_transmissions(Reader(), [3], [8], targets, batch_size=2) as result:
        np.testing.assert_array_equal(result.read(targets),
                                      [[0, 1, np.nan, np.nan, np.nan, np.nan, 1]])


def test_child_zygosity_cannot_select_an_unanchored_duo_at_the_tested_marker(tmp_path):
    bgen = tmp_path / 'one-site.bgen'
    with ExitStack() as stack:
        writer = _PhasedWriter(stack, bgen, [f'i{i}'.encode() for i in range(6)])
        # Genotyped parents (0, 1, 2) are heterozygous. Their children carry
        # 0, 1, or 2 alternate alleles, respectively.
        writer.write(b'1', 5000, b'rs1', b'A', b'G', np.array([0, 0, 0, 0, 0, 1]),
                     np.array([1, 1, 1, 0, 1, 1]))
        writer.finish()
    with prepare_duo_transmissions(bgen, [3, 4, 5], [0, 1, 2], [0]) as result:
        assert np.isnan(result.read([0])).all()


def test_flanking_labels_match_enumerated_masked_state_paths():
    parent = np.array([[0, 0], [0, 1], [1, 0], [0, 0], [1, 1], [0, 1]])
    child = np.array([[0, 1], [1, 1], [1, 0], [1, 0], [0, 1], [0, 1]])
    cross = np.array([0, .01, .05, .02, .1, .01])
    paths = np.indices((4,) * len(cross)).reshape(len(cross), -1)
    posterior = []
    for mask in range(len(cross)):
        prob = np.full(paths.shape[1], .25)
        for j, state in enumerate(paths):
            if j:
                p = .001 * (j == mask or parent[j, 0] != parent[j, 1])
                p = p * (1 - cross[j]) + (1 - p) * cross[j]
                c = .001 * (j == mask or child[j, 0] != child[j, 1])
                prob *= np.where(state // 2 == paths[j - 1] // 2, 1 - p, p)
                prob *= np.where(state % 2 == paths[j - 1] % 2, 1 - c, c)
            if j != mask:
                prob *= np.where(parent[j, state // 2] == child[j, state % 2], .999, .001)
        posterior.append(prob[paths[mask] % 2 == 0].sum() / prob.sum())
    posterior = np.asarray(posterior)
    for cutoff in (.55, .9, .99, .999):
        expected = np.where(posterior >= cutoff, 0, np.where(1 - posterior >= cutoff, 1, -1))
        labels, _, _ = call_parental_origin(np.stack((parent, child)), [[0, 1]], cross,
                                            minimum_posterior=cutoff, flanking_only=True)
        np.testing.assert_array_equal(labels[0], expected)
