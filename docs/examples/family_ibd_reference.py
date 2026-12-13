"""Offline family IBD exercise. Usage: python family_ibd_reference.py NEW_FOLDER"""
import csv
import gzip
from pathlib import Path
import sys

import h5py
import numpy as np

from snipar.scripts import family, ibd, rdr


def vcf(path, people, bp, calls):
    with path.open("w") as out:
        out.write("##fileformat=VCFv4.2\n##contig=<ID=22>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        print(
            "#CHROM",
            "POS",
            "ID",
            "REF",
            "ALT",
            "QUAL",
            "FILTER",
            "INFO",
            "FORMAT",
            *people,
            sep="\t",
            file=out,
        )
        for j, x in enumerate(bp):
            print(
                22,
                x,
                "s%d" % j,
                "A",
                "G",
                ".",
                "PASS",
                ".",
                "GT",
                *(f"{a}|{b}" for a, b in calls[:, j]),
                sep="\t",
                file=out,
            )


def prepare(out):
    rng = np.random.default_rng(61216)
    bp = np.arange(20_000_000, 35_000_000, 25_000)
    q = rng.uniform(0.15, 0.5, len(bp))

    def people(n):
        return (rng.random((n, len(bp), 2)) < q[None, :, None]).astype(int)

    # The calibration panel contains no relative of a test child.
    vcf(out / "panel.vcf", [f"ref{i}" for i in range(600)], bp, people(600))
    names, gt = [], []
    with (out / "ped.txt").open("w") as ped:
        print("FID IID FATHER_ID MOTHER_ID", file=ped)
        for i, k in enumerate((2, 2, 3, 2)):
            father, mother = people(2)
            if i == 1:
                # A cross-parent match on homolog 0 makes child 0 autozygous
                # here. Child 1 inherits the other maternal homolog.
                mother[100:500, 0] = father[100:500, 0]
            if i == 3:
                # The children inherit AC and BD. A and D are copies of one
                # ancestral sequence, even though no child is autozygous.
                mother[180:420, 1] = father[180:420, 0]
            if i:
                names.append(f"father{i}")
                gt.append(father)
            for j in range(k):
                child = f"child{i}_{j}"
                names.append(child)
                print(f"f{i}", child, f"father{i}", f"mother{i}", file=ped)
                paternal = np.full(len(bp), int(j == 2))
                if i == 3:
                    paternal[:] = j
                if i == 0 and j == 1:
                    paternal[300:] = 1
                maternal = np.full(len(bp), j % 2)
                x = np.arange(len(bp))
                gt.append(np.stack([father[x, paternal], mother[x, maternal]], axis=1))
    vcf(out / "children.vcf", names, bp, np.stack(gt))
    # Add the fourth family's mother without changing the children's phase.
    # Only this family is needed for the second analysis.
    vcf(out / "quad.vcf", [*names[-3:], "mother3"], bp, np.stack([*gt[-3:], mother]))


def inspect_parents(out, common):
    ibd.main(ibd.parser.parse_args([
        *common, "--vcf", str(out / "quad.vcf"), "--pedigree", str(out / "ped.txt"),
        "--ibd-reference", str(out / "panel@.ibd.reference.tsv.gz"),
        "--hbd", "--family-posteriors", "--p_error", "0.001", "--out", str(out / "quad@"),
    ]))
    with h5py.File(out / "quad22.ibd.posterior.hdf5") as h:
        t = h["hbd/typed"]
        people = t["ids"][0].astype(str)
        assert people.tolist() == ["child3_0", "child3_1", "", "", "father3", "mother3"]
        j = np.argmin(abs(h["positions"][:] - 27_500_000))
        # Paternal copy 0 and maternal copy 1 match. The children
        # received AC and BD, so no physical transmission was repeated.
        p = t["matches"][0, j]
        r = t["parents"][0, j, 2]
        np.testing.assert_allclose(r, .5 * p.sum(), atol=1.e-6)
        assert p[1] > .95 and h["probabilities"][0, j, 0] > .95
        np.testing.assert_allclose(t["phase"][0, j, :2], [[1, 1, 1], [1, 0, 0]], atol=.05)
        print(f"Both parents typed at {h['positions'][j]:,} bp. "
              f"Parental R = {r:.3f}, P(father 0 matches mother 1) = {p[1]:.3f}")


def run(out):
    out.mkdir(parents=True, exist_ok=False)
    prepare(out)
    common = ["--threads", "1", "--no-quality-filter"]
    ibd.main(
        ibd.parser.parse_args(
            [*common, "--make-reference", "--vcf", str(out / "panel.vcf"), "--out", str(out / "panel@")]
        )
    )
    family.main(
        family.parser.parse_args(
            [
                *common,
                "--vcf",
                str(out / "children.vcf"),
                "--pedigree",
                str(out / "ped.txt"),
                "--ibd-reference",
                str(out / "panel@.ibd.reference.tsv.gz"),
                "--hbd",
                "--impute",
                "--p_error",
                "0.001",
                "--out",
                str(out / "family@"),
            ]
        )
    )
    posterior = out / "family22.ibd.posterior.hdf5"
    with h5py.File(posterior) as h:
        cm = h["genetic_map_cm"][:]
    # This toy mask is the entire observed span. In a study, use the actual
    # intersection of callable tracts, phase support and sibling marker support.
    mask = out / "mask.tsv"
    mask.write_text(f"chrom\tstart_cm\tend_cm\n22\t{cm[0]}\t{cm[-1]}\n")
    rdr.main(
        [
            "sibling-hbd",
            "--posterior",
            str(posterior),
            "--mask",
            str(mask),
            "--out",
            str(out / "sibling_states.tsv.gz"),
        ]
    )
    with h5py.File(out / "family22.hdf5") as h:
        assert (h["hbd_num_sibships"][:] == 4).all()
    with gzip.open(out / "sibling_states.tsv.gz", "rt") as f:
        moments = {(row["id1"], row["id2"]): row for row in csv.DictReader(f, delimiter="\t")}
    with gzip.open(out / "familygenome.ibd.relatedness.tsv.gz", "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == len(moments) == 6
    print("Sibling 1   Sibling 2    T/2     F1     F2      R      D")
    for row in rows:
        a, b = row["ID1"], row["ID2"]
        tx, f, g, r, d = [float(row[key + "_cM"]) for key in ("PropIBD", "F1", "F2", "R", "D")]
        assert abs(d - (r - 0.5 * (f + g))) < 1.0e-8
        np.testing.assert_allclose(
            [f, g, r], [float(moments[a, b][k]) for k in ("F1", "F2", "R")], atol=1.0e-7
        )
        if a.startswith("child3"):
            # Transmission count T is zero. GRDR still detects relatedness.
            assert tx < 0.01 and max(f, g) < 0.01 and r > 0.05
        print(f"{a:11} {b:11} {tx:6.3f} {f:6.3f} {g:6.3f} {r:6.3f} {d:6.3f}")
    inspect_parents(out, common)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    run(Path(sys.argv[1]))
