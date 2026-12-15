"""Synthetic end-to-end validation of anonymous source discovery and transmission."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

from snipar.wfadmix.estimate import fit_file, read_text
from snipar.wfadmix.learn import _align, _save_json, fit, project
from snipar.wfadmix.origin import score
from snipar.wfadmix.phase import phase

SITES = 500
EFFECTS = np.array([8., -5., 0.])
SWITCH = 1.2


def _table(file):
    with read_text(file) as f:
        yield from csv.DictReader(f, delimiter="\t")


def _vcf(path, data):
    with read_text(path, "wt") as f:
        print("##fileformat=VCFv4.2", "##reference=synthetic", "##contig=<ID=1>", "##contig=<ID=2>",
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">', sep="\n", file=f)
        print(*"#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split(), *data, sep="\t", file=f)
        genotypes = np.stack(list(data.values()), axis=1)
        codes = np.array(["0|0", "0|1", "1|0", "1|1"])
        for j, row in enumerate(genotypes):
            c, p = j // SITES + 1, (j % SITES + 1) * 200000
            print(c, p, f"{c}:{p}:A:G", "A", "G", ".", "PASS", ".", "GT",
                  *codes[row[:, 0] * 2 + row[:, 1]], file=f, sep="\t")


def simulate(out, seed=817, families=120):
    """Two synthetic autosomes, unrelated discovery and independent target pedigrees."""
    if families < 12:
        raise ValueError("Use at least twelve families for the three designs")
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    rng = np.random.default_rng(seed)
    m = SITES * 2
    index = np.arange(m)
    starts = index % SITES == 0
    distance = rng.uniform(.05, .32, m)
    distance[starts] = 0
    cm = distance.reshape(2, SITES).cumsum(axis=1).reshape(-1)
    with (out / "map.tsv").open("w") as f:
        print("chrom\tpos\tcm", file=f)
        for j in index:
            print(j // SITES + 1, (j % SITES + 1) * 200000, f"{cm[j]:.10f}", sep="\t", file=f)
    background = rng.uniform(.15, .85, (m, 1))
    freq = rng.beta(4 * background, 4 * (1-background), size=(m, 3))
    weight = np.where(starts | ((index + 1) % SITES == 0), .5, 1.)
    weight /= weight.sum()

    def mosaics(q):
        # Redraw at each chromosome start or after ancestry breakpoints.
        events = starts | (rng.random(m) < -np.expm1(-8 * distance / 100))
        source = rng.choice(3, size=events.sum(), p=q)[events.cumsum()-1]
        # Modest correlation of neighboring alleles due to shared quantiles.
        u = rng.random(m)
        copied = (rng.random(m // 2) < .2) & (source[::2] == source[1::2])
        u[1::2] = np.where(copied, u[::2], u[1::2])
        return np.column_stack([source, u < freq[index, source]]).astype(np.int8)

    def founder(q):
        return np.stack([mosaics(q), mosaics(q)], axis=1)

    def flip(rate):
        events = rng.random(m) < -.5 * np.expm1(-2 * rate * distance / 100)
        bits = events.reshape(2, SITES)
        bits[:, 0] = rng.integers(2, size=2)
        return (bits.cumsum(axis=1).reshape(-1) % 2).astype(np.int8)

    def transmit(parent):
        return parent[index, flip(1.)]

    def prop(path):
        return (weight[:, None] * np.eye(3)[path].mean(axis=1)).sum(axis=0)

    def shuffled(person):
        order = flip(SWITCH)
        return person[index[:, None], np.stack([order, 1-order], axis=1)], order

    def mixture():
        return rng.dirichlet([.9, .9, .9])

    train = {}
    for i in range(180):
        q = np.eye(3)[rng.integers(3)] if rng.random() < .5 else mixture()
        train[f"u{i:04d}"] = shuffled(founder(q))[0][:, :, 1]
    _vcf(out / "discovery.vcf.gz", train)
    (out / "unrelated.txt").write_text("".join(s + "\n" for s in train))

    gt, ancestry, origins = {}, {}, {}
    rows, true_scores = [], []
    for i in range(families):
        fid = f"f{i:04d}"
        npar = [2, 1, 0][i % 3]
        nchild = 1 + int(npar == 0) + int(i % 5 == 0)
        if i % 7 == 0:
            q = np.eye(3)[rng.integers(3)]
            q1, q2 = q, q
        elif i % 11 == 0:
            q1, q2 = np.eye(3)[rng.choice(3, 2, replace=False)]
        else:
            q1, q2 = mixture(), mixture()
        parents = [founder(q1), founder(q2)]
        ids = [fid + "_p1" if npar else "", fid + "_p2" if npar == 2 else ""]
        roles = ["mother", "father"] if i % 2 else ["father", "mother"]
        roles = [("unknown" if i % 4 == 0 else role) if ident else ""
                 for role, ident in zip(roles, ids)]
        for ident, person in zip(ids, parents):
            if ident:
                data, _ = shuffled(person)
                gt[ident], ancestry[ident] = data[:, :, 1], data[:, :, 0]
        parental = [prop(p[:, :, 0]) for p in parents]
        shared = rng.normal(scale=.7) + (parental[0] + parental[1]) @ np.array([.7, -.5, 0.])
        for j in range(nchild):
            ident = f"{fid}_c{j+1}"
            child = np.stack([transmit(p) for p in parents], axis=1)
            data, order = shuffled(child)
            gt[ident], ancestry[ident] = data[:, :, 1], data[:, :, 0]
            if npar:
                origins[ident] = order + 1
            score_x = prop(child[:, :, 0])
            score_t = prop(child[:, :1, 0]) / 2
            y = 165 + shared + score_x @ EFFECTS + rng.normal(scale=.35)
            rows.append([fid, ident, *ids, *roles, f"{y:.8f}"])
            missing = [""] * 3
            true_scores.append([*score_x, *(parental[0] if npar else missing),
                                *(parental[1] if npar == 2 else missing), *(score_t if npar else missing)])
    header = "family child parent1 parent2 role1 role2 y".split()
    _vcf(out / "statistical.vcf.gz", gt)
    with (out / "families.tsv").open("w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    truth = out / "truth"
    truth.mkdir(exist_ok=True)
    with (truth / "scores.tsv").open("w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header + [f"{prefix}_{k}" for prefix in ("x", "p1", "p2", "t1") for k in "ABC"])
        for row, values in zip(rows, true_scores):
            writer.writerow(row + values)
    np.savez_compressed(truth / "truth.npz", seed=seed, names=list(gt), freq=freq,
                        ancestry=np.stack(list(ancestry.values()), axis=1), typed=list(origins),
                        origins=np.stack(list(origins.values()), axis=1))


def audit(out):
    """Read simulation truth only after completing the anonymous analysis."""
    out = Path(out)
    with np.load(out / "truth/truth.npz", allow_pickle=False) as z:
        names, freq, actual = z["names"].tolist(), z["freq"], z["ancestry"]
        typed, target, seed = z["typed"].tolist(), z["origins"], int(z["seed"])
    with np.load(out / "model/model.npz", allow_pickle=False) as model:
        f = model["freq"]
    result = dict(seed=seed, people=len(names), selected_k=f.shape[1], known_k=3)
    if f.shape[1] != 3:
        result["status"] = "Cannot align candidate sources one-to-one"
        _save_json(out / "audit.json", result)
        return result
    perm, similarity = _align(freq, f)
    source_names = [f"C{i+1}" for i in perm]
    result.update(status="ok", learned_labels_for_ABC=source_names, frequency_cosine=similarity.tolist())
    ids = [names.index(s) for s in typed]
    hp, swap = np.zeros_like(target), np.zeros_like(target)
    count = 0
    for count, row in enumerate(_table(out / "phase/orientation.tsv"), start=1):
        j, i = divmod(count-1, len(typed))
        if (row["child"] != typed[i] or int(row["chrom"]) != 1 + j // SITES
                or int(row["pos"]) != 200000 * (1 + j % SITES)):
            raise ValueError("Phase audit order mismatch")
        hp[j, i], swap[j, i] = int(row["hap"]), int(row["swap"])
    if count != target.size:
        raise ValueError("Phase audit missing rows")
    actual[:, ids] = np.where(swap[:, :, None], actual[:, ids, ::-1], actual[:, ids])
    called = hp != 0
    result["phase"] = dict(
        typed_child_sites=target.size, resolved=int(called.sum()),
        true_switches=int(np.count_nonzero(np.diff(target.reshape(2, SITES, -1), axis=1))),
        accuracy_resolved=float((hp[called] == target[called]).mean()) if called.any() else None,
        correct_slot1_after_swaps=float((swap + 1 == target).mean()))
    paths = np.empty_like(actual)
    conf = np.empty_like(actual, dtype=float)
    count = 0
    for count, row in enumerate(_table(out / "calls.tsv.gz"), start=1):
        j, i = divmod(count - 1, len(names))
        if (row["sample"] != names[i] or int(row["chrom"]) != 1 + j // SITES
                or int(row["pos"]) != 200000 * (1 + j % SITES)):
            raise ValueError("Call audit order mismatch")
        paths[j, i] = [source_names.index(row[k]) for k in ("hap1", "hap2")]
        conf[j, i] = [float(row[k]) for k in ("conf1", "conf2")]
    if 2 * count != actual.size:
        raise ValueError("Call audit missing rows")
    correct = paths == actual
    single = actual.max(axis=(0, 2)) == actual.min(axis=(0, 2))
    whole = paths.max(axis=(0, 2)) == paths.min(axis=(0, 2))
    err = np.eye(3)[paths].mean(axis=(0, 2)) - np.eye(3)[actual].mean(axis=(0, 2))
    result["ancestry"] = dict(
        haplotype_accuracy=float(correct.mean()), mean_confidence=float(conf.mean()),
        global_fraction_rmse=float(np.sqrt(np.mean(err**2))),
        single_source_people=int(single.sum()),
        single_source_correct_whole_genome=int((single & whole & correct.all(axis=(0, 2))).sum()),
        mosaic_people=int((~single).sum()), mosaic_called_single=int((~single & whole).sum()),
        mosaic_accuracy=float(correct[:, ~single].mean()) if (~single).any() else None)
    recovered = fit_file(out / "score/scores.tsv", source_names[:2], source_names[2])
    oracle = fit_file(out / "truth/scores.tsv", ["A", "B"], "C")
    result.update(units="cm per 1.0 (100%) substitution for C", axes=["A", "B"],
                  generating=EFFECTS[:2].tolist())
    for label, fits in [("learned", recovered), ("oracle", oracle)]:
        result[label] = {}
        for design, model in fits["models"].items():
            stats = {k: model[k] for k in ("status", "families", "children") if k in model}
            for key in ("beta", "se", "lower", "upper"):
                if key in model:
                    stats[key] = model[key]
            result[label][design] = stats
    _save_json(out / "audit.json", result)
    return result


def demo(out, seed=817, families=120, k=(2, 3, 4)):
    out = Path(out)
    if min(k) < 2:
        raise ValueError("A family regression needs at least two sources")
    simulate(out, seed, families)
    fam, grid = out / "families.tsv", out / "map.tsv"
    info = fit(out / "discovery.vcf.gz", grid, out / "unrelated.txt", k, out / "model")
    sources = info["sources"]
    phase(fam, out / "statistical.vcf.gz", grid, out / "phase", switch_rate=SWITCH)
    vcf = out / "phase/phased.vcf"
    project(out / "model/model.npz", vcf, grid, out / "calls.tsv.gz")
    score(fam, vcf, out / "calls.tsv.gz", grid, sources, out / "score", phase_dir=out / "phase")
    _save_json(out / "estimates.json", fit_file(out / "score/scores.tsv", sources[:-1], sources[-1]))
    audit(out)
