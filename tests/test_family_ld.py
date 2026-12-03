"""Direct family LD, native file interfaces and bivariate moments."""
import json

import h5py
import numpy as np
import pandas as pd
import pytest
from bed_reader import to_bed

from snipar.family_ld import fit_moments, score_contrasts
from snipar.family_ld_reference import family_halves
from snipar.scripts.family_ld import main


def test_exact_streamed_and_per_probe_halves():
    rng = np.random.default_rng(77)
    x = rng.normal(size=(28, 14))
    x[:14, -1] = 0.0
    half = np.arange(28) >= 14
    scales = np.linspace(0.4, 1.1, 14)
    with np.errstate(invalid="ignore", divide="ignore"):
        a, b = [(d.T @ d) / np.sum(d * d, axis=0)[:, None] / scales for d in (x[:14], x[14:])]
    expected = (a * b).sum(axis=1)
    ld, _, _ = score_contrasts(x, half, scales, exact=True, column_block=5)
    np.testing.assert_allclose(ld, expected)
    calls = [
        score_contrasts(
            x,
            half,
            scales,
            probes=19,
            column_block=c,
            probe_block=p,
            save_projections=True,
            return_probe_halves=True,
        )
        for c, p in [(3, 5), (8, 7)]
    ]
    for first, second in zip(*calls):
        np.testing.assert_allclose(first, second, atol=1e-10)
    ld, pa, pb, sub = calls[0]
    np.testing.assert_allclose((pa * pb).mean(axis=1), ld, rtol=1e-6)
    np.testing.assert_allclose(np.average(sub, axis=1, weights=[10, 9]), ld)


def test_pooled_transfer_and_projections():
    rng = np.random.default_rng(119)
    x = rng.normal(size=(32, 11))
    scale = np.linspace(0.55, 0.85, 11)
    transfer = (x.T @ x) / (x * x).sum(axis=0)[:, None] / scale
    exact, _, _ = score_contrasts(x, None, scale, exact=True)
    np.testing.assert_allclose(exact, (transfer**2).sum(axis=1))
    approx, a, b = score_contrasts(x, None, scale, probes=21, save_projections=True)
    np.testing.assert_array_equal(a, b)
    np.testing.assert_allclose(approx, (a * b).mean(axis=1), rtol=3e-7)


def test_related_pedigrees_stay_together(tmp_path):
    ped = np.array([[f, f + "C", f + "P", "0"] for f in "abcd"])
    grm = tmp_path / "edges.seg"
    grm.write_text("ID1 ID2 PropIBD\naC bC .13\n")
    half = family_halves(ped, 7, grm=str(grm))
    assert half["aC"] == half["bP"]
    assert len(set(half.values())) == 2
    grm.write_text("ID1 ID2 PropIBD\naC bC .13\nbC cC .17\ncC dC .3\n")
    with pytest.raises(ValueError, match="two informative independent components"):
        family_halves(ped, 7, grm=str(grm))


def test_variance_correlation_and_unidentified_ratio():
    n, m = 120, 37
    ld = np.linspace(0.2, 4, n)
    se = np.linspace(0.04, 0.20, n)
    z1 = np.sqrt(1.3 + 0.18 * ld / (m * se**2))
    result = fit_moments(
        ld,
        np.column_stack((z1 * se, -2 * z1 * se)),
        np.column_stack((se, 2 * se)),
        np.arange(n) // 10,
        m,
        0.4,
        [1.0, 4.0],
    )
    metrics = result["metrics"]
    np.testing.assert_allclose(metrics["seg_h2_1"]["estimate"], 0.072)
    np.testing.assert_allclose(metrics["seg_h2_2"]["estimate"], 0.072)
    np.testing.assert_allclose(metrics["v12"]["estimate"], -0.36)
    np.testing.assert_allclose(metrics["rg"]["estimate"], -1.0)
    np.testing.assert_allclose(metrics["intercept12"]["estimate"], -1.3)
    iv = fit_moments(ld, z1 * se, se, np.arange(n) // 10, m, probe_ld=np.column_stack((ld, ld)))
    np.testing.assert_allclose(iv["metrics"]["v1"]["estimate"], 0.18)

    low = 1.5 - 0.001 * ld / (m * se**2)
    assert min(low) > 0
    negative = fit_moments(
        ld,
        np.column_stack((z1 * se, np.sqrt(low) * se)),
        np.column_stack((se, se)),
        np.arange(n) // 10,
        m,
    )
    assert negative["metrics"]["v2"]["estimate"] < 0
    assert np.isnan(negative["metrics"]["rg"]["estimate"])


def test_sibling_reference_king_and_summary_formats(tmp_path):
    n, m = 24, 16
    ids = [f"F{i}_{j}" for i in range(n) for j in (1, 2)]
    rng = np.random.default_rng(56)
    g = rng.integers(0, 3, size=(2 * n, m), dtype=np.int8)
    markers = [f"rs{i}" for i in range(m)]
    bed = tmp_path / "obs.bed"
    to_bed(
        bed,
        g,
        properties=dict(
            iid=ids,
            sid=markers,
            chromosome=["1"] * m,
            bp_position=np.arange(101, 101 + m),
            allele_1=["A"] * m,
            allele_2=["G"] * m,
        ),
        count_A1=True,
    )
    ped = tmp_path / "ped"
    ped.write_text(
        "FID IID FATHER_ID MOTHER_ID\n"
        + "".join(f"F{i} F{i}_{j} P{i} M{i}\n" for i in range(n) for j in (1, 2))
    )
    king = tmp_path / "king"
    king.write_text("ID1\tID2\tInfType\n" + "".join(f"F{i}_1\tF{i}_2\tFS\n" for i in range(n)))
    ages = tmp_path / "ages"
    ages.write_text("IID age sex\n" + "".join(f"{iid} 40 M\n" for iid in ids))
    for label, options in [
        ("ped", ["--pedigree", str(ped)]),
        ("king", ["--king", str(king), "--agesex", str(ages)]),
    ]:
        cache = tmp_path / f"{label}.npz"
        main(["score", "--bed", str(bed), *options, "--out", str(cache), "--exact"])
        with np.load(cache) as f:
            assert set(f["snp"]) == set(markers)
            assert f["sibling"] == 2 * n
            assert np.isfinite(f["ld"]).all()
    with np.load(tmp_path / "ped.npz") as ref:
        ld = ref["ld"]
    file_t = tmp_path / "stats.sumstats.gz"
    file_h = tmp_path / "stats.sumstats.hdf5"
    se = np.linspace(0.025, 0.09, m)
    beta = np.sqrt(1.12 * se**2 + 0.16 * ld / m)
    # Deliberately reverse allele order, variant order and effect sign in trait 2.
    table = pd.DataFrame(
        dict(
            chromosome="1",
            SNP=markers,
            pos=np.arange(101, 101 + m),
            A1="G",
            A2="A",
            direct_Beta=-beta,
            direct_SE=se,
        )
    )
    table.iloc[::-1].to_csv(file_t, sep=" ", index=False)
    bim = np.array([[1, rs, 101 + i, "A", "G"] for i, rs in enumerate(markers)], dtype="S")
    with h5py.File(file_h, "w") as f:
        f["bim"] = bim
        f["estimate_cols"] = np.array(["direct"], "S")
        f["estimate"] = beta[:, None]
        f["estimate_ses"] = se[:, None]
        f["sigma_0"] = 1.0
    out = tmp_path / "result.json"
    main(
        [
            "rg",
            "--cache",
            str(tmp_path / "ped.npz"),
            "--trait1",
            str(file_h),
            "--trait2",
            str(file_t),
            "--phenotype-variances",
            "1",
            "1",
            "--out",
            str(out),
        ]
    )
    result = json.loads(out.read_text())
    assert result["n_test"] == m
    np.testing.assert_allclose(result["metrics"]["rg"]["estimate"], 1.0)
    np.testing.assert_allclose(result["metrics"]["v1"]["estimate"], 0.16)
    assert result["metrics"]["v1"]["se"] < 1e-8

    one_shot = tmp_path / "single.json"
    main(
        [
            "h2",
            "--bed",
            str(bed),
            "--pedigree",
            str(ped),
            "--exact",
            "--sumstats",
            str(file_h),
            "--write-cache",
            str(tmp_path / "saved.npz"),
            "--out",
            str(one_shot),
        ]
    )
    summary = json.loads(one_shot.read_text())
    assert summary["n_test"] == m
    np.testing.assert_allclose(summary["metrics"]["v1"]["estimate"], 0.16)
    with np.load(tmp_path / "saved.npz") as ref:
        assert str(ref["reference_mode"]) == "split"
        np.testing.assert_allclose(ld, ref["ld"])
    main(
        [
            "score",
            "--bed",
            str(bed),
            "--pedigree",
            str(ped),
            "--reference-mode",
            "pooled",
            "--out",
            str(tmp_path / "pooled.npz"),
            "--save-projections",
            "--probes",
            "8",
        ]
    )
    with np.load(tmp_path / "pooled.npz") as ref:
        assert str(ref["reference_mode"]) == "pooled"
        np.testing.assert_array_equal(ref["project_a"], ref["project_b"])
        np.testing.assert_allclose(
            ref["ld"], (ref["project_a"] * ref["project_b"]).mean(axis=1), rtol=1e-6
        )
