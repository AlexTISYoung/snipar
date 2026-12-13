"""Learn anonymous sources from unrelated genotypes and decode phased copies."""
from __future__ import annotations

import argparse
import csv
import json
from itertools import zip_longest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.special import logsumexp

from .estimate import read_text
from .lai import _output
from .phase import digest

MODEL = "wfadmix-em-1"
GT = {"0|0": b"\x00\x00", "0|1": b"\x00\x01", "1|0": b"\x01\x00", "1|1": b"\x01\x01"}


def _save_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def _read(vcf, map_path, work, unrelated=None):
    """Read marker rows once to a temporary 2-byte-per-diploid disk array."""
    sites = []
    prev = (0, 0)
    with read_text(vcf) as src, read_text(map_path) as table, (work / "gt").open("wb") as raw:
        for line in src:
            if line.startswith("#CHROM\t"):
                names = line.rstrip("\r\n").split("\t")[9:]
                break
        else:
            raise ValueError("Missing VCF header")
        if not names or len(set(names)) != len(names) or "" in names:
            raise ValueError("Empty or duplicate VCF sample IDs")
        selected = names
        columns = {s: i + 9 for i, s in enumerate(names)}
        if unrelated is not None:
            with read_text(unrelated) as f:
                selected = [s.strip() for s in f if s.strip()]
            if not selected or len(set(selected)) != len(selected) or set(selected) - columns.keys():
                raise ValueError("Expected unique unrelated IDs present in VCF, one per line")
        use = [columns[s] for s in selected]
        reader = csv.DictReader(table, delimiter="\t")
        if not {"chrom", "pos", "cm"} <= set(reader.fieldnames or []):
            raise ValueError("Map requires chrom, pos, cm")
        for fields, row in zip_longest(src, reader):
            if fields is None or row is None:
                raise ValueError("VCF and map lengths differ")
            f = fields.rstrip("\r\n").split("\t")
            if len(f) != len(names) + 9:
                raise ValueError("Unexpected VCF row width")
            chrom, pos, cm = f[0], int(f[1]), float(row["cm"])
            key = (int(chrom.removeprefix("chr")), pos)
            if (row["chrom"] != chrom or int(row["pos"]) != pos or not np.isfinite(cm)
                    or not 1 <= key[0] <= 22 or pos < 1 or key <= prev
                    or (key[0] == prev[0] and (chrom != sites[-1][0] or cm < sites[-1][2]))):
                raise ValueError("VCF/map mismatch or unsorted autosomal markers")
            ref, alt = f[3:5]
            if (f[6] != "PASS" or ref == alt or len(ref) != 1 or len(alt) != 1
                    or ref not in "ACGT" or alt not in "ACGT" or "PS" in f[8].split(":")):
                raise ValueError("Need PASS biallelic SNPs in chromosome-wide phase")
            i = f[8].split(":").index("GT")
            try:
                raw.write(b"".join(GT[f[j].split(":")[i]] for j in use))
            except (IndexError, KeyError) as err:
                raise ValueError(f"Missing or unphased GT at {chrom}:{pos}") from err
            sites.append((chrom, pos, cm, ref, alt))
            prev = key
    if not sites:
        raise ValueError("Empty VCF")
    grid = np.array(sites, dtype=[("chrom", "U5"), ("pos", "i8"), ("cm", "f8"),
                                  ("ref", "U1"), ("alt", "U1")])
    for chrom in np.unique(grid["chrom"]):
        cm = grid["cm"][grid["chrom"] == chrom]
        if cm[-1] <= cm[0]:
            raise ValueError("Need positive genetic span on each chromosome")
    g = np.memmap(work / "gt", dtype=np.uint8, mode="r", shape=(len(grid), len(use), 2))
    return selected, grid, g


def _blocks(m):
    for start in range(0, m, 1024):
        yield slice(start, min(m, start + 1024))


def _unit_rows(a):
    return a / a.sum(axis=1, keepdims=True)


def _cov_embedding(x, rank, rng):
    """Randomized power iteration on a sample covariance, without forming it."""
    h = rng.normal(size=(x.shape[1], min(rank + 4, x.shape[1])))
    for _ in range(4):
        accum = np.zeros_like(h)
        for b in _blocks(len(x)):
            z = x[b].astype(float)
            z -= z.mean(1, keepdims=True)
            accum += z.T @ (z @ h)
        h, r = np.linalg.qr(accum, mode="reduced")
    # The small Rayleigh quotient rotates out the oversampling directions.
    moment = np.zeros((h.shape[1], h.shape[1]))
    for b in _blocks(len(x)):
        z = x[b].astype(float)
        z -= z.mean(1, keepdims=True)
        proj = z @ h
        moment += proj.T @ proj
    values, vec = np.linalg.eigh(moment)
    return (h @ vec[:, ::-1]) * np.sqrt(values[::-1].clip(min=0))


def _start(coords, k, rng):
    # Seed widely separated groups in the shared genome-wide embedding.
    n = len(coords)
    if k == 1:
        return np.ones((n, 1))
    x = coords[:, :k-1]
    centers = [x[rng.integers(n)]]
    for _ in range(k-1):
        d = ((x[:, None] - centers) ** 2).sum(axis=2).min(axis=1)
        if d.sum() < 1e-10:
            raise ValueError("Too few distinct training profiles for requested K")
        centers.append(x[rng.choice(n, p=d / d.sum())])
    for _ in range(10):
        assignment = ((x[:, None] - centers)**2).sum(axis=2).argmin(axis=1)
        for j in range(k):
            if (assignment == j).any():
                centers[j] = x[assignment == j].mean(axis=0)
    return .9 * np.eye(k)[assignment] + .1 / k


def _frequency(x, q):
    # Beta(1/2, 1/2) pseudocounts keep finite emissions at rare sites.
    f = np.empty((len(x), q.shape[1]))
    for b in _blocks(len(x)):
        f[b] = (.5 + x[b] @ q) / (1 + 2 * q.sum(axis=0))
    return f


def _em(x, f, q, iterations, learn_f=False):
    """EM for allele counts. Only a block of marker x person cells is expanded."""
    for _ in range(iterations):
        counts = np.zeros_like(q)
        for b in _blocks(len(x)):
            p = f[b] @ q.T
            alt, ref = x[b] / p, (2 - x[b]) / (1 - p)
            counts += alt.T @ f[b] + ref.T @ (1 - f[b])
            if learn_f:
                a, r = f[b] * (alt @ q), (1 - f[b]) * (ref @ q)
                f[b] = (a + .5) / (a + r + 1)
        q = _unit_rows(q * counts + 1e-8)
    return q


def _project_q(x, f, iterations=35):
    return _em(x, f, np.full((x.shape[1], f.shape[1]), 1. / f.shape[1]), iterations)


def _likelihood(x, f, q):
    out = np.zeros(len(q))
    for b in _blocks(len(x)):
        p = f[b] @ q.T
        out += (x[b] * np.log(p) + (2 - x[b]) * np.log1p(-p)).sum(axis=0)
    return out / (2 * len(x))


def _align(ref, candidate):
    # Remove each marker's background frequency before matching components.
    a = ref - ref.mean(axis=1, keepdims=True)
    b = candidate - candidate.mean(axis=1, keepdims=True)
    scale = np.linalg.norm(a, axis=0)[:, None] * np.linalg.norm(b, axis=0)[None, :]
    similarity = (a.T @ b) / np.maximum(scale, 1e-12)
    perm = linear_sum_assignment(-similarity)[1]
    return perm, similarity[np.arange(len(perm)), perm].clip(-1, 1)


def _train(x, k_values, starts, iterations, seed):
    """Choose K on individuals withheld from emission fitting, masking test sites."""
    m, n = x.shape
    ks = sorted(set(k_values))
    if not ks or min(ks) < 1 or n < max(30, 5 * max(ks)) or m < 50:
        raise ValueError("Need K >= 1, at least max(30, 5K) unrelated people and 50 markers")
    if starts < 1 or iterations < 1 or not np.any(x.max(axis=1) > x.min(axis=1)):
        raise ValueError("Need positive iterations, starts and varying genotypes")
    rng = np.random.default_rng(seed)
    hold = rng.permutation(n)[:n // 5]
    train = np.ones(n, bool)
    train[hold] = False
    masked = np.zeros(m, bool)
    masked[rng.permutation(m)[:m // 5]] = True
    discovery = x[:, train]
    validation = x[:, hold]
    embedding = _cov_embedding(discovery, max(ks) - 1, rng)
    records, scores, winners = {}, {}, {}
    for k in ks:
        fits = []
        for _ in range(starts):
            q = _start(embedding, k, rng)
            f = _frequency(discovery, q)
            q = _em(discovery, f, q, iterations, learn_f=True)
            fits.append((float(_likelihood(discovery, f, q).mean()), f))
        best = max(range(len(fits)), key=lambda z: fits[z][0])
        f = fits[best][1]
        winners[k] = f
        qtest = _project_q(validation[~masked], f[~masked])
        scores[k] = _likelihood(validation[masked], f[masked], qtest)
        records[str(k)] = dict(
            log_likelihood_per_allele=[t[0] for t in fits], selected_start=best,
            aligned_min_cosine=[float(_align(f, other)[1].min()) if k > 1 else 1.
                                for _, other in fits],
            heldout_log_likelihood_per_allele=float(scores[k].mean()))
    best = max(ks, key=lambda j: scores[j].mean())
    eligible = []
    for k in ks:
        delta = scores[best] - scores[k]
        se = delta.std(ddof=1) / np.sqrt(len(hold))
        records[str(k)].update(gap_to_best=float(delta.mean()), paired_se=float(se))
        if delta.mean() <= se:
            eligible.append(k)
    selected = min(eligible)
    f = winners[selected].copy()
    q = _em(x, f, _project_q(x, f), iterations, learn_f=True)
    order = np.argsort(-q.sum(axis=0), kind="stable")
    f = f[:, order]
    return f, dict(k=selected, sources=[f"C{i+1}" for i in range(selected)],
                   seed=seed, starts=starts, iterations=iterations, candidates=records,
                   validation_people=len(hold), validation_sites=int(masked.sum()),
                   unrelated=n, markers=m, mean_membership=q[:, order].mean(0).tolist())


def _renew(grid, generations):
    renew = np.ones(len(grid))
    same = grid["chrom"][1:] == grid["chrom"][:-1]
    renew[1:][same] = -np.expm1(-generations * np.diff(grid["cm"])[same] / 100)
    return renew


def _settings(generations, single_prior, shrink, batch):
    if (not np.isfinite(generations) or generations <= 0 or not 0 < single_prior < 1
            or not 0 <= shrink <= 1 or batch < 1):
        raise ValueError("Need generations and batch > 0, prior in (0,1), shrinkage in [0,1]")


def _infer(gt, f, renew, single_prior, shrink, evidence=None):
    q = _project_q(gt.sum(axis=2, dtype=np.uint8), f)
    # Give minority tracts a chance under the mosaic arm, even near a corner.
    p, w = _decode(gt, f, (1 - shrink) * q + shrink / f.shape[1], renew, single_prior, evidence)
    return p, w, q


def fit(vcf, map_path, unrelated, k, out, starts=3, iterations=25, seed=625,
        generations=10., single_prior=.2, shrink=.25, batch=64):
    _settings(generations, single_prior, shrink, batch)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as tmp:
        people, grid, g = _read(vcf, map_path, Path(tmp), unrelated)
        f, info = _train(g.sum(axis=-1, dtype=np.uint8), k, starts, iterations, seed)
        # One linked refinement on the discovery subjects only. The ancestry
        # assignments weight both counts in the allele-frequency update.
        renew = _renew(grid, generations)
        alt, total = np.full_like(f, .5), np.ones_like(f)
        for i in range(0, len(people), batch):
            gt = g[:, i:i + batch]
            posterior, _, _ = _infer(gt, f, renew, single_prior, shrink)
            alt += np.einsum("ijk,ij->ik", posterior, gt.reshape(len(f), -1), dtype=float)
            total += posterior.sum(axis=1, dtype=float)
            del posterior
        updated = alt / total
        info.update(generations=generations, single_prior=single_prior, shrink=shrink,
                    linked_emission_rmse=float(np.sqrt(np.mean((updated - f)**2))))
        f = updated
    np.savez_compressed(out / "model.npz", version=MODEL, grid=grid, freq=f)
    _save_json(out / "diagnostics.json", info)
    return info


def _subset(training, grid, allow_subset):
    if np.array_equal(training, grid):
        return slice(None)
    if not allow_subset:
        raise ValueError("Projection grid differs from learned grid. Verify markers and phase.")
    index = []
    j = 0
    for site in grid:
        while j < len(training) and training[j] != site:
            j += 1
        if j == len(training):
            raise ValueError("Projection requires ordered subset matching coordinates, alleles and cM")
        index.append(j)
        j += 1
    return index


def _decode(gt, f, q, renew, single_prior, evidence=None):
    """Posterior for phased copies, conditional on plug-in individual mixtures.

    With single_prior probability a sample draws one source for both copies
    throughout the genome. The other arm is a chromosome-reset haploid HMM.
    """
    m, n, _ = gt.shape
    # Optional composite likelihood powers for the chromosome LD experiment.
    # These multiply log evidence in BOTH arms, without modifying transitions.
    alt, ref = f, 1-f
    log_alt, log_ref = np.log(f), np.log1p(-f)
    if evidence is not None:
        u = np.asarray(evidence, dtype=float)
        if u.shape != (m,) or not np.all((u > 0) & (u <= 1)):
            raise ValueError("Expected one finite evidence weight in (0, 1] per marker")
        log_alt *= u[:, None]
        log_ref *= u[:, None]
        alt, ref = np.exp(log_alt), np.exp(log_ref)
    h = gt.reshape(m, 2*n)
    prior = q.repeat(2, axis=0)
    a = np.empty((m, 2*n, f.shape[1]), dtype=np.float32)
    alpha, ll = prior, np.zeros(2*n)
    for j in range(m):
        pred = alpha * (1-renew[j]) + prior * renew[j]
        val = pred * np.where(h[j, :, None], alt[j], ref[j])
        scale = val.sum(axis=1)
        ll += np.log(scale)
        alpha = val / scale[:, None]
        a[j] = alpha
    x = gt.sum(axis=2, dtype=np.uint8)
    pure_ll = x.T @ log_alt + (2-x).T @ log_ref
    log_joint = np.column_stack([ll.reshape(n, 2).sum(axis=1) + np.log1p(-single_prior),
                                 pure_ll + np.log(single_prior / f.shape[1])])
    weights = np.exp(log_joint - logsumexp(log_joint, axis=1, keepdims=True))
    w = weights.repeat(2, axis=0)
    beta = np.ones_like(prior)
    for j in range(m - 1, -1, -1):
        prob = _unit_rows(a[j] * beta)
        a[j] = w[:, :1] * prob + w[:, 1:]
        v = np.where(h[j, :, None], alt[j], ref[j]) * beta
        beta = _unit_rows((1-renew[j]) * v + renew[j] * (prior * v).sum(axis=1, keepdims=True))
    return a, weights


def project(model, vcf, map_path, out, allow_subset=False, generations=10.,
            single_prior=.2, shrink=.25, batch=64, evidence=None):
    _settings(generations, single_prior, shrink, batch)
    out = Path(out)
    outputs = [out, Path(str(out) + ".samples.tsv"), Path(str(out) + ".json")]
    inputs = dict(model=model, vcf=vcf, map=map_path)
    if {p.resolve() for p in outputs} & {Path(p).resolve() for p in inputs.values()}:
        raise ValueError("Output must differ from inputs")
    hashes = {key: digest(path) for key, path in inputs.items()}
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        work = Path(tmp)
        people, grid, g = _read(vcf, map_path, work)
        with np.load(model, allow_pickle=False) as data:
            if str(data["version"]) != MODEL:
                raise ValueError("Unsupported model format")
            training = data["grid"]
            f = data["freq"][_subset(training, grid, allow_subset)]
        if not (np.isfinite(f).all() and np.all((f > 0) & (f < 1))):
            raise ValueError("Invalid learned frequencies")
        m, n, k = len(grid), len(people), f.shape[1]
        labels = [f"C{j+1}" for j in range(k)]
        renew = _renew(grid, generations)
        calls = np.memmap(work / "calls", dtype="i4", mode="w+", shape=(m, n, 2))
        conf = np.memmap(work / "conf", dtype="f4", mode="w+", shape=(m, n, 2))
        weights, mixtures = np.empty((n, k + 1)), np.empty((n, k))
        for i in range(0, n, batch):
            b = slice(i, min(n, i + batch))
            subset = g[:, b]
            post, weights[b], mixtures[b] = _infer(subset, f, renew, single_prior, shrink, evidence)
            calls[:, b] = post.argmax(axis=2).reshape(subset.shape)
            conf[:, b] = post.max(axis=2).reshape(subset.shape)
            del post
        with _output(out) as dst:
            dst.write("chrom\tpos\tsample\thap1\thap2\tconf1\tconf2\n")
            for site, block, prob in zip(grid, calls, conf):
                start = f'{site["chrom"]}\t{site["pos"]}\t'
                for sample, (i, j), (p, r) in zip(people, block, prob):
                    dst.write(f"{start}{sample}\t{labels[i]}\t{labels[j]}\t{p:.6g}\t{r:.6g}\n")
        with _output(str(out) + ".samples.tsv") as dst:
            print("sample", "single_weight", *("q_" + s for s in labels),
                  *("single_" + s for s in labels), sep="\t", file=dst)
            for sample, q, w in zip(people, mixtures, weights):
                print(sample, 1-w[0], *q, *w[1:], sep="\t", file=dst)
        detail = {str(c): dict(training=int((training["chrom"] == c).sum()),
                               projected=int((grid["chrom"] == c).sum()))
                  for c in np.unique(training["chrom"])}
        hashes["calls"] = digest(out)
        info = dict(projection_format=MODEL, sha256=hashes,
                    samples=n, markers=m, chromosomes=detail, generations=generations,
                    single_prior=single_prior, shrink=shrink, single_weight_ge_0_9=int((weights[:, 0] <= .1).sum()),
                    allow_subset=allow_subset, sources=labels)
        if evidence is not None:
            import hashlib
            info["evidence_sha256"] = hashlib.sha256(np.asarray(evidence, dtype="<f8").tobytes()).hexdigest()
        _save_json(str(out) + ".json", info)
        return info


def projection_metadata(calls, vcf, map_path, sources):
    """Verify a learned projection without requiring a sidecar on external LAI calls."""
    sidecar = Path(str(calls) + ".json")
    if not sidecar.exists():
        return None
    info = json.loads(sidecar.read_text())
    if not isinstance(info, dict):
        return None
    # The original learned projection report predates projection_format.
    legacy = {"single_weight_ge_0_9", "single_prior", "allow_subset", "shrink"} <= info.keys()
    if not legacy and not str(info.get("projection_format", "")).startswith("wfadmix-"):
        return None
    if info.get("projection_format") != MODEL or not isinstance(info.get("sha256"), dict):
        raise ValueError("Unverified learned projection. Rerun learn project with this software version.")
    hashes = info["sha256"]
    for name, path in (("vcf", vcf), ("map", map_path), ("calls", calls)):
        if digest(path) != hashes.get(name):
            raise ValueError("Learned projection does not match " + name)
    model = hashes.get("model")
    if not isinstance(model, str) or len(model) != 64 or set(model) - set("0123456789abcdef"):
        raise ValueError("Missing or invalid learned model checksum")
    if sorted(info.get("sources", [])) != sorted(sources):
        raise ValueError("Source labels differ from the learned projection")
    return dict(model_sha256=model, sources=info["sources"], generations=info["generations"],
                single_prior=info["single_prior"], shrink=info["shrink"])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(required=True, dest="command")
    train = subs.add_parser("fit", help="Discover source frequencies from unrelated people")
    train.add_argument("--unrelated", required=True, help="One sample ID per line without a header")
    train.add_argument("--k", type=int, nargs="+", default=[2, 3, 4],
                       help="Candidate source counts (default 2 3 4), or one fixed K")
    train.add_argument("--starts", type=int, default=3, help="Initializations per K (default 3)")
    train.add_argument("--iterations", type=int, default=25, help="Global EM updates per fit (default 25)")
    train.add_argument("--seed", type=int, default=625, help="Validation split and starts (default 625)")
    proj = subs.add_parser("project", help="Infer local ancestry on phased GT")
    proj.add_argument("--model", required=True, help="Path to model.npz")
    proj.add_argument("--allow-subset", action="store_true", help="Permit a strict ordered subset of trained sites")
    for cmd in (train, proj):
        cmd.add_argument("--generations", type=float, default=10., help="Source redraws per Morgan (default 10)")
        cmd.add_argument("--single-prior", type=float, default=.2, help="Mass on a single source across both homologues (default .2)")
        cmd.add_argument("--shrink", type=float, default=.25, help="Shrink mosaic proportions toward uniform (default .25)")
        cmd.add_argument("--batch", type=int, default=64, help="People per HMM batch (default 64)")
        cmd.add_argument("--vcf", required=True, help="Complete phased PASS SNPs")
        cmd.add_argument("--map", dest="map_path", required=True, help="Matched chrom, pos, cm TSV")
        cmd.add_argument("--out", required=True, help="Model directory" if cmd == train else "Calls .tsv[.gz]")
    for step, label in (("simulate", "Generate synthetic discovery and family VCFs"),
                        ("demo", "Run the complete synthetic example and audit"),
                        ("audit", "Evaluate a matching synthetic run against held-out truth")):
        p = subs.add_parser(step, help=label)
        p.add_argument("--out", required=True, type=Path)
        if step == "demo":
            p.add_argument("--k", type=int, nargs="+", default=[2, 3, 4])
        if step != "audit":
            p.add_argument("--seed", type=int, default=817)
            p.add_argument("--families", type=int, default=120)
    args = vars(parser.parse_args(argv))
    command = args.pop("command")
    if command == "fit":
        fit(**args)
    elif command == "project":
        project(**args)
    else:
        from . import learn_demo
        getattr(learn_demo, command)(**args)


if __name__ == "__main__":
    main()
