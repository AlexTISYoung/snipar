"""Whole-chromosome inheritance experiment based on 1000 Genomes Phase 3."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import time
from collections import Counter
from itertools import groupby
from pathlib import Path

import numpy as np

SOURCES = ["A", "B", "C"]
EFFECT = np.array([8., -5., 0.])  # arbitrary simulation units per full replacement


def _json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def _hash(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def _open(path, mode="rt"):
    return (gzip.open if str(path).endswith((".gz", ".bgz")) else open)(path, mode)


def _records(path):
    with _open(path) as f:
        yield from csv.DictReader(f, delimiter="\t")


def _split(panel, names, refs, families, seed):
    """One disjoint assignment of diploid donors per family, role and source."""
    index = {s: i for i, s in enumerate(names)}
    if len(index) != len(names):
        raise ValueError("Duplicate source VCF sample IDs")
    by_group = {s: [] for s in ("AFR", "EAS", "EUR")}
    seen = set()
    for row in _records(panel):
        s, group = row["sample"], row["super_pop"]
        if s in seen:
            raise ValueError("Duplicate panel sample ID")
        seen.add(s)
        if s in index and group in by_group and row["pop"] not in {"ASW", "ACB"}:
            by_group[group].append(index[s])
    rng = np.random.default_rng(seed)
    need = refs + 2 * families
    if any(len(g) < need for g in by_group.values()):
        raise ValueError(f"Each source requires at least {need} disjoint panel members")
    groups = rng.permutation(list(by_group))
    use = np.stack([rng.permutation(by_group[group])[:need] for group in groups])
    # Shuffled order, no population labels or encoded IDs in discovery VCF.
    order = rng.permutation(3 * refs)
    train = use[:, :refs].flatten()[order]
    founders = use[:, refs:].reshape(3, families, 2).transpose(1, 2, 0)
    return train, order // refs, founders


def _parse_map(path):
    with _open(path) as f:
        data = [line.split() for line in f if line.strip()]
    if not data or any(len(r) != 4 or r[0].removeprefix("chr") != "22" for r in data):
        raise ValueError("Expected chromosome 22 PLINK map")
    pos = np.array([int(r[3]) for r in data])
    cm = np.array([float(r[2]) for r in data])
    if (np.any(np.diff(pos) <= 0) or not np.isfinite(cm).all() or np.any(np.diff(cm) < 0)
            or cm[-1] <= cm[0]):
        raise ValueError("Need increasing physical map and nondecreasing cM with positive span")
    return pos, cm


def _vcf(path, samples, grid, gt):
    """Write only derived SNPs, with fresh IDs, to a private run directory."""
    alleles = np.array([b"0|0", b"0|1", b"1|0", b"1|1"], dtype="S3")
    with _open(path, "wb") as stream:
        stream.write(b'##fileformat=VCFv4.2\n##reference=GRCh37\n##contig=<ID=22,length=51304566>\n')
        stream.write(b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">\n')
        stream.write(("\t".join(["#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT"] + samples)
                      + "\n").encode())
        for (pos, ref, alt), row in zip(grid, gt):
            fields = alleles[2 * row[:, 0] + row[:, 1]]
            stream.write(f"22\t{pos}\t22:{pos}:{ref}:{alt}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t".encode()
                         + b"\t".join(fields.tolist()) + b"\n")


def _extract(vcf, panel, map_path, out, families=150, refs=64, min_bp=2900, seed=1167):
    if families < 12 or refs < 10 or min_bp <= 0:
        raise ValueError("Need >=12 families, >=10 discovery people per source and positive spacing")
    out = Path(out)
    out.mkdir(mode=0o700, parents=True, exist_ok=True)
    (out / "truth").mkdir(mode=0o700, exist_ok=True)
    xp, fp = _parse_map(map_path)
    qc = Counter()
    grid, values = [], []
    with _open(vcf, "rb") as stream:
        for row in stream:
            if row.startswith(b"#CHROM\t"):
                names = row.rstrip().decode().split("\t")[9:]
                break
        else:
            raise ValueError("Missing source VCF header")
        train, labels, donors = _split(panel, names, refs, families, seed)
        use = np.r_[train, donors.ravel()]
        last = -1
        for p, rows in groupby(stream, key=lambda row: int(row.split(b"\t", 2)[1])):
            rec = next(rows)
            qc["positions"] += 1
            if p <= last or rec.split(b"\t", 1)[0] not in (b"22", b"chr22"):
                raise ValueError("Use a sorted single-chromosome 22 VCF")
            last = p
            if next(rows, None) is not None:
                qc["duplicate_position"] += 1
                continue
            if p < xp[0] or p > xp[-1]:
                qc["outside_map"] += 1
                continue
            if grid and p - grid[-1][0] < min_bp:
                qc["spacing"] += 1
                continue
            parts = rec.rstrip(b"\r\n").split(b"\t", 9)
            ref, alt = parts[3:5]
            if (parts[6] != b"PASS" or len(ref) != 1 or len(alt) != 1
                    or ref not in b"ACGT" or alt not in b"ACGT" or ref == alt):
                qc["variant_filter"] += 1
                continue
            if parts[8] != b"GT":
                raise ValueError("Expected Phase 3 GT-only VCF format")
            # An aggregate ALT count below the required reference count can
            # never pass the discovery MAF filter. Avoid parsing these rare sites.
            if parts[7].startswith(b"AC=") and int(parts[7][3:].split(b";", 1)[0]) < .1 * len(train):
                qc["low_maf"] += 1
                continue
            raw = parts[9] + b"\t"
            if len(raw) != 4 * len(names):
                raise ValueError("Unexpected sample count or GT width")
            fields = np.frombuffer(raw, dtype=np.uint8).reshape(-1, 4)[use]
            gt = fields[:, ::2] - ord("0")
            if fields[:, 1].min() != ord("|") or fields[:, 1].max() != ord("|") or gt.max() > 1:
                qc["unphased_missing"] += 1
                continue
            mac = int(gt[:len(train)].sum())
            if min(mac, 2 * len(train) - mac) < .1 * len(train):
                qc["low_maf"] += 1
                continue
            grid.append((p, ref.decode(), alt.decode()))
            values.append(gt)
    if len(grid) < 50:
        raise ValueError("Fewer than 50 common SNPs on the retained grid")
    pos = np.array([r[0] for r in grid])
    cm = np.interp(pos, xp, fp)
    if cm[-1] <= cm[0]:
        raise ValueError("Retained sites have zero genetic span")
    all_gt = np.stack(values)
    ref_gt = all_gt[:, :len(train)]
    # [marker, family, parental identity, source, homolog]
    founder_gt = all_gt[:, len(train):].reshape(len(grid), families, 2, 3, 2)
    names = [f"R{i:04d}" for i in range(len(train))]
    _vcf(out / "reference.vcf.gz", names, grid, ref_gt)
    (out / "discovery.vcf.gz").write_bytes((out / "reference.vcf.gz").read_bytes())
    (out / "unrelated.txt").write_text("".join(x + "\n" for x in names))
    (out / "reference.tsv").write_text("".join(f"{x}\t{SOURCES[y]}\n" for x, y in zip(names, labels)))
    with (out / "map.tsv").open("w") as tab, (out / "plink.map").open("w") as plink:
        print("chrom\tpos\tcm", file=tab)
        for p, c in zip(pos, cm):
            print(f"22\t{p}\t{c:.12g}", file=tab)
            print(f"22\t.\t{c:.12g}\t{p}", file=plink)
    freq = np.stack([ref_gt[:, labels == s, :].mean(axis=(1, 2)) for s in range(3)], axis=1)
    np.savez_compressed(out / "truth/donors.npz", grid=np.array(grid), cm=cm, founder_gt=founder_gt, freq=freq)
    info = dict(seed=seed, families=families, reference_per_source=refs, min_bp=min_bp,
                markers=len(pos), start=int(pos[0]), end=int(pos[-1]), cm=float(cm[-1]-cm[0]),
                filters=dict(qc), inputs_sha256={key: _hash(path) for key, path in
                                               [("vcf", vcf), ("panel", panel), ("map", map_path)]})
    _json(out / "input.json", info)
    return info


def _timed(log, func, *args, **kwargs):
    """Call from a new Python process for isolated peak resident memory."""
    import resource
    import sys
    start = time.perf_counter()
    proc = time.process_time()
    result = func(*args, **kwargs)
    report = dict(wall_seconds=round(time.perf_counter()-start, 3),
                  cpu_seconds=round(time.process_time()-proc, 3),
                  peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss *
                  (1 if sys.platform == "darwin" else 1024))
    _json(log, report)
    return result


def train(out, k=(2, 3, 4)):
    from snipar.wfadmix.learn import fit
    out = Path(out)
    return fit(out / "discovery.vcf.gz", out / "map.tsv", out / "unrelated.txt", k,
               out / "model", generations=8.)


def _weights(pos):
    gaps = np.diff(pos)
    if len(pos) < 2 or np.any(gaps <= 0):
        raise ValueError("Need at least two ordered SNPs")
    return (np.r_[0., gaps] + np.r_[gaps, 0.]) / (2 * gaps.sum())


def _generate(out, switch_rate=2., generations=8.):
    if not np.isfinite([switch_rate, generations]).all() or min(switch_rate, generations) <= 0:
        raise ValueError("Need positive finite switch and source redraw rates")
    out = Path(out)
    info = json.loads((out / "input.json").read_text())
    with np.load(out / "truth/donors.npz", allow_pickle=False) as data:
        grid, cm, donors = data["grid"], data["cm"], data["founder_gt"]
    rng = np.random.default_rng(info["seed"] + 1)
    m = len(grid)
    weight = _weights(grid[:, 0].astype(int))
    distances = np.r_[0., np.diff(cm) / 100.]
    marker = np.arange(m)

    def ancestry(q):
        changes = rng.random(m) < -np.expm1(-generations * distances)
        changes[0] = True
        return rng.choice(3, changes.sum(), p=q)[changes.cumsum()-1].astype(np.uint8)

    def founder(i, parent, q):
        # For each source, each parental homologue has a different donor copy.
        paths = np.stack([ancestry(q), ancestry(q)], axis=1)
        gt = donors[marker[:, None], i, parent, paths, np.arange(2)]
        return np.stack([paths, gt], axis=2)

    def meiosis(parent):
        start = rng.integers(2)
        which = (start + rng.poisson(distances).cumsum()) % 2
        return parent[marker, which]

    def prop(path):
        return np.array([np.sum((path == j) * weight[:, None]) / 2 for j in range(3)])

    people, rows, exact, observed = [], [], [], []
    missing = [""] * 3
    for i in range(info["families"]):
        fid = f"F{i:04d}"
        npar = (2, 1, 0)[i % 3]
        nchild = 2 + int(i % 2 == 0) if not npar else 1
        # A minority of same-source pairs test the model's constant paths.
        if i % 10 == 0:
            q = np.repeat(np.eye(3)[[rng.integers(3)]], 2, axis=0)
        else:
            shared = rng.dirichlet(np.full(3, 2.))
            q = rng.dirichlet(8 * shared + .4, size=2)
        parents = [founder(i, p, q[p]) for p in range(2)]
        scores = [prop(person[:, :, 0]) for person in parents]
        role = ("mother", "father") if rng.integers(2) == 0 else ("father", "mother")
        ids = [fid + "_P1" if npar else "", fid + "_P2" if npar == 2 else ""]
        for name, person in zip(ids, parents):
            if name:
                people.append(name)
                observed.append(person)
        family_effect = rng.normal(scale=.65) + (scores[0] + scores[1]) @ np.array([.8, -.4, 0])
        for j in range(nchild):
            child = np.stack([meiosis(p) for p in parents], axis=1)
            x = prop(child[:, :, 0])
            t = prop(child[:, :1, 0])
            y = x @ EFFECT + family_effect + rng.normal(scale=.55)
            cid = fid + f"_C{j+1}"
            people.append(cid)
            observed.append(child)
            rows.append([fid, cid, *ids, role[0] if npar else "", role[1] if npar == 2 else "",
                         f"{y:.10f}"])
            exact.append([*x, *(scores[0] if npar else missing), *(scores[1] if npar == 2 else missing),
                          *(t if npar else missing)])
    fields = "family child parent1 parent2 role1 role2 y".split()
    with (out / "families.tsv").open("w") as fam, (out / "truth/scores.tsv").open("w") as oracle:
        print(*fields, sep="\t", file=fam)
        print(*fields, *(f"{prefix}_{s}" for prefix in ("x", "p1", "p2", "t1") for s in SOURCES),
              sep="\t", file=oracle)
        for row, values in zip(rows, exact):
            print(*row, sep="\t", file=fam)
            print(*row, *values, sep="\t", file=oracle)
    data = np.stack(observed, axis=1)
    a, gt = data[:, :, :, 0], data[:, :, :, 1]
    clean = np.broadcast_to(rng.integers(2, size=len(people), dtype=np.uint8), gt.shape[:-1])
    switches = rng.poisson(switch_rate * distances[:, None], size=clean.shape)
    switched = (clean ^ (switches.cumsum(axis=0) % 2).astype(np.uint8))
    for condition, orient in (("clean", clean), ("switch", switched)):
        folder = out / condition
        folder.mkdir(exist_ok=True)
        _vcf(folder / "statistical.vcf.gz", people, grid, np.where(orient[:, :, None], gt[:, :, ::-1], gt))
    np.savez_compressed(out / "truth/families.npz", names=people, ancestry=a, heterozygous=gt[:, :, 0] != gt[:, :, 1],
                        clean=clean, switch=switched)
    info.update(samples=len(people), children=len(rows), switch_rate=switch_rate, generations=generations,
                switch_events=int(switches.sum()), switch_intervals=int((switches % 2).sum()),
                single_source_pairs=1 + (info["families"] - 1) // 10, generating=EFFECT[:2].tolist(),
                units="simulated outcome units per full source fraction replacing C")
    _json(out / "simulation.json", info)
    return info


def simulate(vcf, panel, map_path, out, families=150, refs=64, min_bp=2900, seed=1167, switch_rate=2.):
    if Path(out).exists() and any(Path(out).iterdir()):
        raise ValueError("Use a fresh private output directory for the simulation")
    _extract(vcf, panel, map_path, out, families, refs, min_bp, seed)
    return _generate(out, switch_rate)


def orient(out, condition):
    from snipar.wfadmix.phase import phase
    out = Path(out)
    folder = out / condition
    rate = json.loads((out / "simulation.json").read_text())["switch_rate"] if condition == "switch" else 0.
    return phase(out / "families.tsv", folder / "statistical.vcf.gz", out / "map.tsv", folder / "phase",
                 switch_rate=rate)


def _ld_weights(haplotypes, assignments, position, cm):
    """Reciprocal local LD scores within 0.25 cM and 250 kb using discovery only."""
    x = haplotypes.astype(float)
    groups = np.unique(assignments)
    for group in groups:
        inside = assignments == group
        x[:, inside] -= x[:, inside].mean(axis=1, keepdims=True)
    norm = np.linalg.norm(x, axis=1)
    x /= np.where(norm > 0, norm, 1.)[:, None]
    df = x.shape[1] - len(groups)
    if df <= 1:
        raise ValueError("Too few haplotypes within learned clusters for LD scores")
    score = np.ones(len(cm))
    for offset in range(1, len(cm)):
        in_bp = (position[offset:] - position[:-offset]) <= 250000
        if not in_bp.any():
            break
        inside = (in_bp & (cm[offset:] - cm[:-offset] <= .25)
                  & (norm[offset:] > 0) & (norm[:-offset] > 0))
        r = np.einsum("ij,ij->i", x[offset:], x[:-offset])
        # Approximate centering under independent directions in residual space.
        contribution = np.where(inside, (df * r**2 - 1) / (df - 1), 0.)
        score[:-offset] += contribution
        score[offset:] += contribution
    return 1. / np.maximum(1., score)


def prepare_ld(out):
    from tempfile import TemporaryDirectory
    from snipar.wfadmix.learn import _project_q, _read
    out = Path(out)
    path = out / "model/model.npz"
    with TemporaryDirectory(dir=out) as tmp, np.load(path, allow_pickle=False) as model:
        _, grid, g = _read(out / "discovery.vcf.gz", out / "map.tsv", Path(tmp), out / "unrelated.txt")
        if not np.array_equal(grid, model["grid"]):
            raise ValueError("LD grid differs from the fitted model")
        q = _project_q(g.sum(axis=2, dtype=np.uint8), model["freq"])
        weights = _ld_weights(g.reshape(len(grid), -1), q.argmax(axis=1).repeat(2), grid["pos"], grid["cm"])
    np.savez_compressed(out / "model/ld.npz", weights=weights, model_hash=_hash(path))
    _json(out / "model/ld.json", dict(markers=len(grid), sum_weights=float(weights.sum()),
          window_cm=.25, window_bp=250000, quantiles_0_25_50_75_100=np.quantile(weights, np.arange(5)/4).tolist()))


def infer(out, condition, ld=False):
    from snipar.wfadmix.learn import project
    out = Path(out)
    folder = out / condition
    generations = json.loads((out / "simulation.json").read_text())["generations"]
    evidence = None
    model = out / "model/model.npz"
    if ld:
        with np.load(out / "model/ld.npz", allow_pickle=False) as d:
            if str(d["model_hash"]) != _hash(model):
                raise ValueError("LD scores do not belong to this frozen model")
            evidence = d["weights"]
    return project(model, folder / "phase/phased.vcf", out / "map.tsv",
                   folder / ("ld_calls.tsv.gz" if ld else "calls.tsv.gz"),
                   generations=generations, evidence=evidence)


def _match(out, expected_model):
    from snipar.wfadmix.learn import _align
    model = out / "model/model.npz"
    if _hash(model) != expected_model:
        raise ValueError("Model changed since projection or panel selection. Recompute before alignment.")
    with np.load(model, allow_pickle=False) as d:
        f = d["freq"]
    if f.shape[1] != 3:
        raise ValueError("Three latent sources required for alignment. Rerun train --k 3 as a sensitivity fit.")
    with np.load(out / "truth/donors.npz", allow_pickle=False) as d:
        perm, similarity = _align(d["freq"], f)
    return [f"C{i+1}" for i in perm], similarity.tolist()


def _projection_model(out, calls, ld):
    """Bind a native projection to the model and evidence used for this benchmark."""
    from snipar.wfadmix.learn import MODEL
    sidecar = Path(str(calls) + ".json")
    if not sidecar.is_file():
        raise ValueError("Missing native projection metadata. Rerun chromosome project.")
    info = json.loads(sidecar.read_text())
    if info.get("projection_format") != MODEL or ("evidence_sha256" in info) != ld:
        raise ValueError("Wrong native projection format or LD evidence for this audit")
    model = info.get("sha256", {}).get("model")
    if ld:
        with np.load(out / "model/ld.npz", allow_pickle=False) as data:
            evidence = hashlib.sha256(np.asarray(data["weights"], dtype="<f8").tobytes()).hexdigest()
            if str(data["model_hash"]) != model or evidence != info["evidence_sha256"]:
                raise ValueError("LD evidence and model do not match the projected calls")
    return model


def analyse(out, condition, calls=None, label="learn", sources=None):
    """Estimate slopes on the frozen marker set. No ancestry calls are relabeled here."""
    from snipar.wfadmix.estimate import fit_file
    from snipar.wfadmix.origin import score
    out = Path(out)
    folder = out / condition
    dst = folder / label
    similarity = None
    if calls is None:
        calls = folder / ("ld_calls.tsv.gz" if label == "learn_ld" else "calls.tsv.gz")
        sources, similarity = _match(out, _projection_model(out, calls, label == "learn_ld"))
    elif not sources:
        sources = SOURCES
    if len(set(sources)) != 3 or len(sources) != 3:
        raise ValueError("Supply three distinct caller labels in simulation A, B, C order")
    phase_dir = folder / "phase"
    qc = score(out / "families.tsv", phase_dir / "phased.vcf", calls, out / "map.tsv",
               sources, dst, phase_dir=phase_dir)
    fit = fit_file(dst / "scores.tsv", list(sources[:2]), sources[2])
    _json(dst / "fit.json", fit)
    return dict(calls=Path(calls), sources=sources, qc=qc, estimates=fit, similarity=similarity)


def _accuracy(hap, het, true, swapped, cols):
    """Compare copy labels to simulated parents, including uncertain MAP swaps."""
    choose = (hap != 0) & het & cols[None, :]
    correct = hap == true + 1
    post_error = (swapped != true) & het
    count = int(choose.sum())
    adj = changes = residual = 0
    for j in np.flatnonzero(cols):
        h = het[:, j]
        adj += max(int(h.sum()) - 1, 0)
        changes += int(np.count_nonzero(np.diff(true[h, j])))
        residual += int(np.count_nonzero(np.diff(post_error[h, j])))
    return dict(heterozygotes=int(het[:, cols].sum()), resolved=count,
                correct=int(correct[choose].sum()),
                accuracy_resolved=float(correct[choose].mean()) if count else None,
                errors_after_map_swap=int(post_error[:, cols].sum()),
                adjacent_heterozygote_pairs=adj, switches_before=changes, switches_after=residual)


def _phase_truth(out, folder, names, orientation, het, pos):
    typed = [r for r in _records(out / "families.tsv") if r["parent1"]]
    lookup = {s: i for i, s in enumerate(names)}
    idx = [lookup[r["child"]] for r in typed]
    tri = np.array([bool(r["parent2"]) for r in typed])
    hap = np.zeros((len(pos), len(typed)), dtype=np.uint8)
    swapped = np.zeros_like(hap)
    with (folder / "phase/orientation.tsv").open() as f:
        head = f.readline().strip().split("\t")
        i_hap, i_swap = head.index("hap"), head.index("swap")
        for j, bp in enumerate(pos):
            for i, person in enumerate(typed):
                row = f.readline().rstrip().split("\t")
                if row[:4] != ["22", str(bp), person["child"], person["parent1"]]:
                    raise ValueError("Orientation order differs from simulated sites or pedigree")
                hap[j, i], swapped[j, i] = int(row[i_hap]), int(row[i_swap])
        if f.readline():
            raise ValueError("Unexpected extra orientation rows")
    before, mask = orientation[:, idx], het[:, idx]
    data = {key: _accuracy(hap, mask, before, swapped, cols) for key, cols in
            [("all", np.ones(len(idx), bool)), ("trios", tri), ("duos", ~tri)]}
    orientation[:, idx] ^= swapped
    return data


def _boundaries(truth, pred, cm, tolerance=.1):
    """One-to-one matches of ancestry transitions within a fixed cM tolerance."""
    hits = real = called = 0
    for a, b in zip(truth.reshape(len(cm), -1).T, pred.reshape(len(cm), -1).T):
        x, y = cm[1:][a[:-1] != a[1:]], cm[1:][b[:-1] != b[1:]]
        real += len(x)
        called += len(y)
        i = j = 0
        while i < len(x) and j < len(y):
            if x[i] < y[j] - tolerance:
                i += 1
            elif y[j] < x[i] - tolerance:
                j += 1
            else:
                hits += 1
                i += 1
                j += 1
    return dict(true_changes=real, called_changes=called, tolerance_cm=tolerance, matched=hits,
                f1=2 * hits / (real + called) if (real + called) else None)


def _load_calls(path, pos, names, sources):
    """Audit external hard or probability calls on every corrected target."""
    ids = {s: j for j, s in enumerate(names)}
    code = {s: j for j, s in enumerate(sources)}
    pred = np.full((len(pos), len(names), 2), 255, dtype=np.uint8)
    prob = np.empty(pred.shape, np.float32)
    with _open(path) as f:
        fields = f.readline().rstrip().split("\t")
        if fields != "chrom pos sample hap1 hap2 conf1 conf2".split():
            raise ValueError("Expected standard WFAdmix long calls header")
        for j, bp in enumerate(pos):
            for _ in names:
                chrom, p, sample, a, b, x, y = f.readline().rstrip("\r\n").split("\t")
                i = ids[sample]
                if chrom != "22" or int(p) != bp or pred[j, i, 0] != 255:
                    raise ValueError("Call grid mismatch or duplicate sample")
                pred[j, i, 0], pred[j, i, 1] = code[a], code[b]
                prob[j, i, 0] = np.nan if x in ("NA", ".", "") else float(x)
                prob[j, i, 1] = np.nan if y in ("NA", ".", "") else float(y)
        if f.readline():
            raise ValueError("Unexpected extra rows in predictions")
    return pred, prob


def _ancestry_accuracy(truth, pred, conf, pos, cm):
    w = _weights(pos)
    n = truth.shape[1]
    right = pred == truth
    high = conf >= .9
    observed = np.isfinite(conf)
    def mean_mask(values):
        return float(w @ values.mean(axis=(1, 2)))
    rmse, dosage, recalls = [], [], []
    for i in range(3):
        delta = (pred == i).sum(axis=2) - (truth == i).sum(axis=2)
        rmse.append(float(np.mean((w @ delta / 2) ** 2)))
        dosage.append(float(w @ (delta ** 2).mean(axis=1)))
        denom = mean_mask(truth == i)
        recalls.append(mean_mask(right & (truth == i))/denom if denom else None)
    single = truth.min(axis=(0, 2)) == truth.max(axis=(0, 2))
    called_single = pred.min(axis=(0, 2)) == pred.max(axis=(0, 2))
    return dict(people=n, haplotype_bp_accuracy=mean_mask(right),
                haplotype_marker_accuracy=float(right.mean()), recall_ABC=recalls,
                global_fraction_rmse=float(np.sqrt(np.mean(rmse))),
                dosage_rmse=float(np.sqrt(np.mean(dosage))),
                confidence_observed=mean_mask(observed),
                high_confidence_fraction=mean_mask(high) if observed.any() else None,
                high_confidence_accuracy=mean_mask(high & right)/mean_mask(high) if high.any() else None,
                single_source_people=int(single.sum()),
                single_source_all_correct=int((single & right.all(axis=(0, 2))).sum()),
                mosaics_called_single=int((~single & called_single).sum()),
                boundaries=_boundaries(truth, pred, cm))


def _audit(out, condition, label, result):
    from snipar.wfadmix.estimate import fit_file
    folder = out / condition
    with np.load(out / "truth/families.npz", allow_pickle=False) as truth:
        names, actual, het = truth["names"].tolist(), truth["ancestry"], truth["heterozygous"]
        orientation = truth[condition]
    grid = list(_records(out / "map.tsv"))
    pos = np.array([int(r["pos"]) for r in grid])
    cm = np.array([float(r["cm"]) for r in grid])
    phase = _phase_truth(out, folder, names, orientation, het, pos)
    truth = np.where(orientation[:, :, None], actual[:, :, ::-1], actual)
    pred, prob = _load_calls(result["calls"], pos, names, result["sources"])
    lai = _ancestry_accuracy(truth, pred, prob, pos, cm)
    oracle = fit_file(out / "truth/scores.tsv", SOURCES[:2], SOURCES[2])
    report = dict(condition=condition, label=label, axes=["A", "B"], baseline="C",
                  units="outcome units per full fraction replacing C",
                  generating=EFFECT[:2].tolist(), labels_for_ABC=result["sources"],
                  component_cosine=result["similarity"], phase=phase, ancestry=lai,
                  score_counts=result["qc"]["counts"], inferred=result["estimates"]["models"],
                  true_transmissions=oracle["models"])
    _json(folder / label / "audit.json", report)
    return report


def audit(out, condition, calls=None, label="learn", sources=None):
    out = Path(out)
    if not label.replace("_", "").replace("-", "").isalnum() or label in ("phase", "truth", "model"):
        raise ValueError("Use a short method name containing letters, digits, _ or -")
    if bool(calls) == (label in ("learn", "learn_ld")):
        raise ValueError("Use learn and learn_ld for native projections, and a distinct --label with --calls")
    result = _timed(out / condition / f"{label}_score_resources.json", analyse,
                    out, condition, calls, label, sources)
    return _timed(out / condition / f"{label}_audit_resources.json", _audit,
                  out, condition, label, result)


def summarize(out):
    """Gather aggregate results separately from generated individual data."""
    out = Path(out)
    summary = out / "aggregate"
    summary.mkdir(exist_ok=True)

    def load(key):
        return json.loads((out / key).read_text())

    for step in ("simulation", "model/diagnostics", "model/ld"):
        name = "model" if step.endswith("diagnostics") else step.split("/")[-1]
        _json(summary / f"{name}.json", load(step+".json"))
    resources = {name: load(name + "_resources.json") for name in ("simulation", "training", "ld")}
    for cond in ("clean", "switch"):
        for label, suffix in (("learn", ""), ("learn_ld", "_ld")):
            _json(summary / f"{cond}{suffix}.json", load(f"{cond}/{label}/audit.json"))
        resources[cond] = {name: load(f"{cond}/{name}_resources.json") for name in
                           ("phase", "project", "learn_score", "learn_audit", "ld_project",
                            "learn_ld_score", "learn_ld_audit")}
    _json(summary / "resources.json", resources)


def run(out, k=(2, 3, 4)):
    """Run each stage in its own process to isolate peak resident memory."""
    import subprocess
    import sys
    out = Path(out)

    def stage(*args):
        runner = Path(__file__).resolve().parents[1] / "run.py"
        subprocess.run([sys.executable, str(runner), "chromosome",
                        *args, "--out", str(out)], check=True)

    stage("train", "--k", *map(str, k))
    count = json.loads((out / "model/diagnostics.json").read_text())["k"]
    if count != 3:
        raise ValueError(f"Selected K={count}, cannot align to 3 truths. Save this fit, then run --k 3 separately.")
    stage("prepare-ld")
    for condition in ("clean", "switch"):
        for name in ("phase", "project", "audit"):
            stage(name, "--condition", condition)
        stage("project", "--condition", condition, "--ld")
        stage("audit", "--condition", condition, "--label", "learn_ld")
    summarize(out)


def main(argv=None, *, prog=None):
    parser = argparse.ArgumentParser(prog=prog, description=__doc__)
    cmds = parser.add_subparsers(required=True, dest="command")
    sim = cmds.add_parser("simulate", help="Generate fresh paired family data from phased GRCh37 chr22")
    sim.add_argument("--vcf", required=True)
    sim.add_argument("--panel", required=True)
    sim.add_argument("--map", dest="map_path", required=True, help="PLINK format GRCh37 chromosome 22")
    sim.add_argument("--families", type=int, default=150)
    sim.add_argument("--refs", type=int, default=64, help="Discovery people per source")
    sim.add_argument("--min-bp", type=int, default=2900)
    sim.add_argument("--seed", type=int, default=1167)
    sim.add_argument("--switch-rate", type=float, default=2., help="Events per Morgan")
    sim.add_argument("--out", type=Path, required=True)
    for name in ("run", "train", "prepare-ld", "phase", "project", "audit", "summarize"):
        p = cmds.add_parser(name, help="Run every post-simulation stage" if name == "run" else name)
        p.add_argument("--out", type=Path, required=True, help="Private simulation directory")
        if name in ("run", "train"):
            p.add_argument("--k", type=int, nargs="+", default=[2, 3, 4])
        elif name in ("phase", "project", "audit"):
            p.add_argument("--condition", choices=("clean", "switch"), required=True)
        if name == "project":
            p.add_argument("--ld", action="store_true", help="Use the discovery-only LD sensitivity weights")
        if name == "audit":
            p.add_argument("--calls", help="External WFAdmix calls generated on the corrected grid")
            p.add_argument("--label", default="learn")
            p.add_argument("--sources", nargs=3, help="External labels in simulation A, B, C order")
    args = vars(parser.parse_args(argv))
    step = args.pop("command")
    out = args["out"]
    if step == "simulate":
        _timed(out / "simulation_resources.json", simulate, **args)
    elif step == "train":
        _timed(out / "training_resources.json", train, **args)
    elif step == "prepare-ld":
        _timed(out / "ld_resources.json", prepare_ld, **args)
    elif step in ("phase", "project"):
        key = "ld_project" if args.get("ld") else step
        _timed(out / args["condition"] / f"{key}_resources.json",
               orient if step == "phase" else infer, **args)
    elif step == "run":
        run(**args)
    elif step == "summarize":
        summarize(out)
    else:
        audit(**args)


if __name__ == "__main__":
    main()
