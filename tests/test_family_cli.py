"""End-to-end checks for the combined family genotype command."""

import gzip
from pathlib import Path

from bed_reader import to_bed
import h5py
import numpy as np
import pytest

from snipar import vcf
from snipar.read.bgen import bgen_is_phased, read_diploid_probabilities
from snipar.scripts import family
from snipar.utilities import open_bgen


def _pedigree(path, rows):
    path.write_text("FID IID FATHER_ID MOTHER_ID\n" + "\n".join(rows) + "\n")
    return path


def _genetic_map(path):
    path.write_text("pposition gposition\n100 0\n200 0.001\n")
    return path


def _write_vcf(path, samples):
    with path.open("w") as stream:
        stream.write("##fileformat=VCFv4.3\n")
        stream.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        stream.write("\t".join(samples) + "\n")
        for pos, calls in enumerate(zip(*samples.values()), 101):
            stream.write(f"1\t{pos}\ts{pos}\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(calls) + "\n")
    return path


def _write_bed(path, chromosome, samples):
    calls = np.array(list(samples.values()), dtype=np.float32)
    count = calls.shape[1]
    positions = np.arange(101, count + 101)
    to_bed(path, calls, properties={
        "iid": list(samples), "sid": [f"s{pos}" for pos in positions],
        "bp_position": positions, "chromosome": [str(chromosome)] * count,
    })


def _run(*args):
    family.main(family.parser.parse_args([str(arg) for arg in args]))


def test_combined_phased_vcf_reads_once_and_retains_complete_trio(tmp_path, monkeypatch):
    count = 64
    pedigree = _pedigree(tmp_path / "pedigree.txt", [
        "sibship a father absent", "sibship b father absent", "trio child sire dam",
    ])
    source = _write_vcf(tmp_path / "input.vcf", {
        "a": ["0|1"] * count,
        "b": ["0|1"] * count,
        "father": ["0|0" if i % 4 == 0 else "0|1" for i in range(count)],
        "child": ["1|0"] * count,
        "sire": ["0|0"] * count,
        "dam": ["1|1"] * count,
        "outside_pedigree": ["0/1"] * count,
    })
    genetic_map = _genetic_map(tmp_path / "map.txt")
    convert_vcf = vcf.convert_vcf
    prepared_samples = []

    def record_conversion(*args, **kwargs):
        result = convert_vcf(*args, **kwargs)
        prefix = result.bgen.replace("@", "1")
        with open_bgen(f"{prefix}.bgen", verbose=False) as reader:
            prepared_samples.append(set(reader.samples))
        return result

    monkeypatch.setattr(vcf, "convert_vcf", record_conversion)
    phased = tmp_path / "origin.vcf.gz"
    output = tmp_path / "result"
    _run("--vcf", source, "--pedigree", pedigree, "--map", genetic_map, "--threads", 1,
         "--p_error", ".001", "--out", output, "--ibd", "--impute", "--parent-origin-out", phased)

    assert prepared_samples == [{"a", "b", "father", "child", "sire", "dam"}]
    assert (tmp_path / "result_chr_1.ibd.segments.gz").is_file()
    with h5py.File(tmp_path / "result_chr_1.ibd.posterior.hdf5") as posterior:
        np.testing.assert_array_equal(posterior["pairs"].asstr()[:], [["a", "b"]])
    with h5py.File(output.with_suffix(".hdf5")) as imputed:
        assert np.isfinite(imputed["imputed_par_gts"][:]).any()
    with gzip.open(phased, "rt") as stream:
        for line in stream:
            if line.startswith("#CHROM"):
                export_ids = line.rstrip().split("\t")[9:]
                break
        for line in stream:
            if not line.startswith("#"):
                genotypes = line.rstrip().split("\t")[9:]
                break
    assert set(export_ids) == {"a", "b", "child"}
    assert genotypes[export_ids.index("child")].split(":")[0] == "0|1"


def test_singleton_duo_imputes_and_exports_phased_bgen_without_ibd(tmp_path):
    count = 32
    source = _write_vcf(tmp_path / "input.vcf", {
        "child": ["0|1"] * count, "father": ["1|1"] * count,
    })
    prepared = vcf.convert_vcf(source, tmp_path / "prepared", output="phased")
    pedigree = _pedigree(tmp_path / "pedigree.txt", ["duo child father 0"])
    output = tmp_path / "result"
    phased = tmp_path / "origin.bgen"
    _run("--bgen", f"{prepared.bgen}.bgen", "--pedigree", pedigree, "--map", _genetic_map(tmp_path / "map.txt"),
         "--threads", 1, "--out", output, "--impute", "--parent-origin-out", phased)

    assert not (tmp_path / "result_chr_1.ibd.segments.gz").exists()
    with h5py.File(output.with_suffix(".hdf5")) as imputed:
        assert np.isfinite(imputed["imputed_par_gts"][:]).all()
    with open_bgen(phased) as reader:
        np.testing.assert_array_equal(reader.samples, ["child"])
        assert bgen_is_phased(reader, 0)
        probabilities = read_diploid_probabilities(reader, np.array([0]), np.arange(count), True)
        np.testing.assert_array_equal(probabilities[0], np.tile([0, 1, 1, 0], (count, 1)))


def test_origin_only_export_protects_vcf_input_resolved_from_prefix(tmp_path):
    source = _write_vcf(tmp_path / "input.vcf", {"child": ["1|0"] * 32, "father": ["0|0"] * 32})
    pedigree = _pedigree(tmp_path / "pedigree.txt", ["duo child father 0"])
    original = source.read_bytes()
    common = ("--vcf", source.with_suffix(""), "--pedigree", pedigree, "--threads", 1,
              "--map", _genetic_map(tmp_path / "map.txt"), "--out", tmp_path / "origin")
    with pytest.raises(ValueError, match="different path"):
        _run(*common, "--parent-origin-out", source)
    assert source.read_bytes() == original

    exported = tmp_path / "offspring.vcf"
    _run(*common, "--parent-origin-out", exported)
    assert "\tGT\t0|1\n" in exported.read_text()
    assert not (tmp_path / "origin.hdf5").exists()
    assert not (tmp_path / "origin_chr_1.ibd.segments.gz").exists()


def test_impute_allows_sibships_without_genotyped_parents_or_explicit_error(tmp_path):
    source = _write_vcf(tmp_path / "input.vcf", {
        "a": ["0/1"] * 32, "b": ["0/1"] * 32,
    })
    pedigree = _pedigree(tmp_path / "pedigree.txt", ["f a absent_f absent_m", "f b absent_f absent_m"])
    output = tmp_path / "result"
    _run("--vcf", source, "--pedigree", pedigree, "--map", _genetic_map(tmp_path / "map.txt"),
         "--threads", 1, "--out", output, "--impute")

    with h5py.File(output.with_suffix(".hdf5")) as imputed:
        assert np.isfinite(imputed["imputed_par_gts"][:]).all()
    assert (tmp_path / "result_chr_1.ibd.posterior.hdf5").is_file()


def test_imputation_uses_chromosome_specific_genotyped_pairs(tmp_path):
    prefix = tmp_path / "input_@"
    columns = 32
    _write_bed(tmp_path / "input_1.bed", 1, {
        "a": [1] * columns, "b": [1] * columns, "singleton": [1] * columns, "father": [0] * columns,
    })
    _write_bed(tmp_path / "input_2.bed", 2, {
        "b": [1] * columns, "singleton": [1] * columns, "father": [0] * columns,
    })
    pedigree = _pedigree(tmp_path / "pedigree.txt", [
        "siblings a missing_f missing_m", "siblings b missing_f missing_m", "duo singleton father 0",
    ])
    output = tmp_path / "result_@"
    _run("--bed", prefix, "--chr_range", 1, 2, "--pedigree", pedigree,
         "--map", _genetic_map(tmp_path / "map.txt"), "--threads", 1, "--out", output, "--impute")

    assert (tmp_path / "result_1.ibd.segments.gz").is_file()
    assert not (tmp_path / "result_2.ibd.segments.gz").exists()
    for chromosome in [1, 2]:
        with h5py.File(Path(str(output).replace("@", str(chromosome)) + ".hdf5")) as imputed:
            assert "duo" in imputed["families"].asstr()[:]
            assert np.isfinite(imputed["imputed_par_gts"][:]).any()


def test_imputation_accepts_existing_ibd_input(tmp_path):
    source = _write_vcf(tmp_path / "input.vcf", {"a": ["0/1"] * 32, "b": ["0/1"] * 32})
    pedigree = _pedigree(tmp_path / "pedigree.txt", ["f a absent_f absent_m", "f b absent_f absent_m"])
    supplied = tmp_path / "supplied"
    with gzip.open(str(supplied) + ".segments.gz", "wt") as output:
        output.write("ID1 ID2 Chr start_coordinate stop_coordinate IBDType\na b 1 101 132 0\n")
    output = tmp_path / "result"
    _run("--vcf", source, "--pedigree", pedigree, "--threads", 1, "--out", output,
         "--impute", "--ibd-input", supplied)
    assert not (tmp_path / "result_chr_1.ibd.segments.gz").exists()
    with h5py.File(output.with_suffix(".hdf5")) as imputed:
        np.testing.assert_array_equal(imputed["imputed_par_gts"][0], np.ones(32))


@pytest.mark.parametrize("n_sibs,guided", [(3, False), (4, True)])
def test_joint_phased_family_uses_all_genotyped_siblings(tmp_path, monkeypatch, n_sibs, guided):
    from snipar import ibd_phased_joint

    # An additional pedigree child is ungenotyped. The observed family, including
    # a genotyped mother when guided, is sufficient for joint inference.
    ids = list("abcd")[:n_sibs]
    pedigree = _pedigree(tmp_path / "pedigree.txt", [
        f"f {child} father mother" for child in [*ids, "absent"]
    ] + ["g x dad mum", "g y dad mum"])
    rng = np.random.default_rng(2091)
    haps = rng.integers(0, 2, size=(4, 64))
    gt = np.array(["0|0", "0|1", "1|0", "1|1"])
    calls = {child: gt[2 * haps[i % 2] + haps[2 + i // 2]] for i, child in enumerate(ids)}
    calls.update(x=calls["a"], y=calls["b"])
    if guided:
        calls["mother"] = gt[2 * haps[2] + haps[3]]
    source = _write_vcf(tmp_path / "input.vcf", calls)
    kernel = ibd_phased_joint.infer_phased_joint_family
    captured = []

    def record(haplotypes, pairs, *args, **kwargs):
        hard, probs = kernel(haplotypes, pairs, *args, **kwargs)
        captured.append((haplotypes.shape[0], pairs, kwargs, hard.copy(), probs.copy()))
        return hard, probs

    monkeypatch.setattr(ibd_phased_joint, "infer_phased_joint_family", record)
    output = tmp_path / "out"
    _run("--impute", "--vcf", source, "--pedigree", pedigree, "--map", _genetic_map(tmp_path / "map"),
         "--threads", 1, "--p_error", ".001", "--joint", "--out", output, "--ibdmatrix")
    assert len(captured) == 1
    count, edges, options, hard, probs = captured[0]
    assert count == n_sibs
    assert len(edges) == n_sibs * (n_sibs - 1) // 2
    assert ("parent_origin" in options) == guided
    if guided:
        assert np.any(options["parent_origin"] >= 0)
        assert np.any(options["other_parent_haplotype"] >= 0)
        assert "parent_haplotype" not in options
    with h5py.File(tmp_path / "out_chr_1.ibd.posterior.hdf5") as result:
        names = result["pairs"].asstr()[:]
        np.testing.assert_allclose(result["probabilities"][:].sum(axis=2), 1, atol=2e-6)
        assert len(names) == len(edges) + 1
        for j, (i, k) in enumerate(edges):
            pair = [ids[i], ids[k]]
            row, = np.flatnonzero((names == pair).all(axis=1))
            np.testing.assert_array_equal(probs[j], result["probabilities"][row])
    with gzip.open(tmp_path / "out_chr_1.ibdmatrix.gz", "rt") as f:
        next(f)
        matrix = {tuple(row[:2]): np.array(row[2:], dtype=int) for row in map(str.split, f)}
    for edge, path in zip(edges, hard):
        np.testing.assert_array_equal(matrix[tuple(ids[i] for i in edge)], path)
    assert (tmp_path / "out_chr_1.ibd.origin.hdf5").exists() == guided
    with h5py.File(output.with_suffix(".hdf5")) as imputation:
        assert np.isfinite(imputation["imputed_par_gts"][:]).any()

    if guided:
        from snipar.scripts import ibd

        # The standalone batched command keeps the four genotyped siblings
        # together even though the pedigree also contains a fifth child.
        captured.clear()
        args = list(map(str, ("--joint", "--vcf", source, "--pedigree", pedigree, "--map", tmp_path / "map",
                           "--p_error", ".001", "--threads", 1, "--batches", 3, "--out", tmp_path / "batch")))
        ibd.main(ibd.parser.parse_args(args))
        assert len(captured) == 1 and len(captured[0][1]) == 6
        with gzip.open(tmp_path / "batch.ibd.relatedness.tsv.gz", "rt") as f:
            header = next(f).split()
            rows = [line.split() for line in f]
        assert len(rows) == 7 and all(row[header.index("N_CHR")] == "1" for row in rows)


@pytest.mark.parametrize('input_format', ['vcf', 'bgen'])
def test_selective_imputation_counts_genotyped_full_sibs_and_retains_parent(tmp_path, input_format):
    calls = {'c1': ['0|1'] * 40, 'c2': ['0|1'] * 40, 'c3': ['1|0'] * 40,
             'mother': ['0|0'] * 40, 'p1': ['0|1'] * 40, 'p2': ['1|0'] * 40,
             'father2': ['1|1'] * 40, 'h1': ['0|1'] * 40}
    source = _write_vcf(tmp_path / 'input.vcf', calls)
    if input_format == 'bgen':
        source = vcf.convert_vcf(source, tmp_path / 'converted', output='phased').bgen
    ped = _pedigree(tmp_path / 'ped', [
        'extended c1 father mother', 'extended c2 father mother', 'other c3 father mother',
        'extended h1 father other_mother', 'p p1 father2 mother2', 'p p2 father2 mother2',
        'p untyped_sib father2 mother2', 'p father2 0 0', 'extended mother 0 0',
    ])
    _run('--' + input_format, source, '--impute', '--min-sibship-size', 3, '--threads', 1,
         '--map', _genetic_map(tmp_path / 'map'), '--pedigree', ped, '--out', tmp_path / 'parent', '--p_error', '.001')
    with h5py.File(tmp_path / 'parent.hdf5') as f:
        assert f.attrs['min_sibship_size'] == 3
        assert len(f['families']) == 1
        assert set(f['pedigree'].asstr()[1:, 1]) == {'c1', 'c2', 'c3'}
        assert np.isfinite(f['imputed_par_gts'][:]).any()
    with h5py.File(tmp_path / 'parent_chr_1.ibd.posterior.hdf5') as f:
        assert {frozenset(pair) for pair in f['pairs'].asstr()[:]} == {
            frozenset(['c1', 'c2']), frozenset(['c1', 'c3']), frozenset(['c2', 'c3'])}
    with h5py.File(tmp_path / 'parent_chr_1.ibd.origin.hdf5') as f:
        assert 'mother' in f['pairs'].asstr()[:]


def test_selective_vcf_skips_genotypes_if_all_qualifying_families_have_both_parents(tmp_path):
    calls = {s: ['0|1'] * 8 for s in ('a', 'b', 'c', 'father', 'mother', 'p', 'q')}
    source = _write_vcf(tmp_path / 'input.vcf', calls)
    ped = _pedigree(tmp_path / 'ped', [f'f {child} father mother' for child in 'abc'] +
                    ['g p absent_f absent_m', 'g q absent_f absent_m'])
    _run('--vcf', source, '--pedigree', ped, '--impute', '--min-sibship-size', 3, '--out', tmp_path / 'select_@', '--chr_range', 1)
    with h5py.File(tmp_path / 'select_1.hdf5') as f:
        assert f.attrs['min_sibship_size'] == 3 and len(f['families']) == 0
    assert not list(tmp_path.glob('*.ibd.*'))


def test_selective_bed_tracks_actual_size_on_each_chromosome(tmp_path):
    for chromosome, samples in [(1, 'abc'), (2, 'ab')]:
        _write_bed(tmp_path / f'in_{chromosome}.bed', chromosome, {k: [1] * 32 for k in samples})
    ped = _pedigree(tmp_path / 'ped', [f'f {c} father mother' for c in 'abc'])
    _run('--bed', tmp_path / 'in_@', '--pedigree', ped, '--chr_range', 1, 2, '--threads', 1,
         '--impute', '--min-sibship-size', 3, '--map', _genetic_map(tmp_path / 'map'),
         '--out', tmp_path / 'parent_@')
    for chromosome, families in [(1, 1), (2, 0)]:
        with h5py.File(tmp_path / f'parent_{chromosome}.hdf5') as f:
            assert len(f['families']) == families
            assert f.attrs['min_sibship_size'] == 3
    assert not (tmp_path / 'parent_2.ibd.posterior.hdf5').exists()
    with gzip.open(tmp_path / 'parent_genome.ibd.relatedness.tsv.gz', 'rt') as f:
        next(f)
        rows = [line.split() for line in f]
    assert len(rows) == 3 and all(row[2] == '1' for row in rows)


def test_empty_vcf_selection_checks_later_headers_before_writing_marker(tmp_path):
    _write_vcf(tmp_path / 'in_1.vcf', {s: ['0|1'] * 8 for s in 'ab'})
    _write_vcf(tmp_path / 'in_2.vcf', {s: ['0|1'] * 8 for s in 'abc'})
    ped = _pedigree(tmp_path / 'ped', [f'f {c} father mother' for c in 'abc'])
    with pytest.raises(ValueError, match='same set of samples'):
        _run('--vcf', tmp_path / 'in_@.vcf', '--pedigree', ped, '--impute', '--min-sibship-size', 3,
             '--out', tmp_path / 'parent_@')
    assert not list(tmp_path.glob('parent_*.hdf5'))


def test_king_selective_imputation_excludes_duplicate_and_keeps_genotyped_parent(tmp_path):
    names = ['mom', 'a', 'b', 'c', 'twinc', 'x', 'y']
    king = tmp_path / 'king'
    king.write_text('ID1\tID2\tInfType\n' + '\n'.join(
        ['a\tb\tFS', 'a\tc\tFS', 'a\ttwinc\tFS', 'twinc\tc\tDup/MZ', 'x\ty\tFS',
         'mom\ta\tPO', 'mom\tb\tPO', 'mom\tc\tPO']) + '\n')
    ages = tmp_path / 'ages'
    ages.write_text('IID age sex\n' + '\n'.join(f'{x} {50 if x == "mom" else 21} F' for x in names))
    source = _write_vcf(tmp_path / 'in.vcf', {s: ['0|0' if s == 'mom' else '0|1'] * 32 for s in names})
    _run('--vcf', source, '--king', king, '--agesex', ages, '--impute', '--min-sibship-size', 3,
         '--out', tmp_path / 'parent', '--threads', 1, '--p_error', '.001', '--map', _genetic_map(tmp_path / 'map'))
    with h5py.File(tmp_path / 'parent.hdf5') as f:
        pedigree = f['pedigree'].asstr()[1:]
        assert set(pedigree[:, 1]) == set('abc')
        assert set(pedigree[:, 3]) == {'mom'}
        assert len(f['families']) == 1


def test_empty_marker_supersedes_existing_parental_file(tmp_path, caplog):
    existing = tmp_path / 'old.hdf5'
    with h5py.File(existing, 'w') as f:
        f['families'] = ['before']
    source = _write_vcf(tmp_path / 'in.vcf', {s: ['0|1'] * 8 for s in 'ab'})
    ped = _pedigree(tmp_path / 'ped', [f'f {c} father mother' for c in 'abc'])
    (tmp_path / 'old_chr_1.ibd.segments.gz').touch()
    _run('--vcf', source, '--pedigree', ped, '--impute', '--min-sibship-size', 3, '--out', existing.with_suffix(''))
    with h5py.File(existing) as f:
        assert len(f['families']) == 0 and f.attrs['min_sibship_size'] == 3
    assert 'is from a previous run' in caplog.text
