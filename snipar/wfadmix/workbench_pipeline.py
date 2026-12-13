"""Internal stages of the family-batched, fixed-model Workbench driver."""

import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path

from .workbench import _open, _prepare_vcf, _rows, _table, pedigree


def _write(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def _read(path):
    return json.loads(path.read_text())


def _vcf(root, stem):
    choices = [p for p in [root / (stem + suffix) for suffix in (".vcf", ".vcf.gz", ".vcf.bgz")]
               if p.is_file()]
    if len(choices) != 1:
        raise ValueError(f"Supply exactly one {stem}.vcf[.gz] under {root}")
    return choices[0]


def demo(root):
    """Create an unlabeled training panel and a switched-phase query, without changing truth."""
    from .workbench_demo import generate

    generate(root)
    with (root / "reference.vcf").open() as source, (root / "train.vcf").open("w") as dest:
        for line in source:
            if line.startswith("#CHROM"):
                fields = line.split()
                labels = [f"U{j:03d}" for j in range(len(fields) - 9)]
                (root / "unrelated.txt").write_text("\n".join(labels) + "\n")
                line = "\t".join(fields[:9] + labels) + "\n"
            dest.write(line)
    original = root / "original.vcf"
    (root / "raw.vcf").rename(original)
    with original.open() as source, (root / "raw.vcf").open("w") as dest:
        for line in source:
            if line.startswith("#CHROM"):
                changed = [i for i, x in enumerate(line.split()[9:], 9) if x.endswith("_C1")]
            if not line.startswith("#"):
                fields = line.split()
                if int(fields[1]) > 50_000_000:
                    for i in changed:
                        fields[i] = fields[i][::-1]
                line = "\t".join(fields) + "\n"
            dest.write(line)


def _batches(rows, limit):
    """Deterministic packing without cutting a family or inspecting phenotypes."""
    groups = defaultdict(list)
    for row in rows:
        groups[row["family"]].append(row)
    people, batch = [], []
    for fid in sorted(groups, key=lambda s: hashlib.sha256(s.encode()).digest()):
        members = sorted({r[k] for r in groups[fid] for k in ("child", "parent1", "parent2") if r[k]})
        if len(members) > limit:
            raise ValueError("An intact family exceeds --people. Increase the limit.")
        if people and len(people) + len(members) > limit:
            yield batch, sorted(people)
            people, batch = [], []
        batch.extend(groups[fid])
        people.extend(members)
    if batch:
        yield batch, sorted(people)


def _split(vcf, batches):
    """Read the preselected target VCF once. Never build a cohort-wide call mask."""
    with _open(vcf) as f, ExitStack() as stack:
        for line in f:
            if line.startswith("#CHROM\t"):
                break
        else:
            raise ValueError("Missing VCF header")
        fields = line.rstrip("\n\r").split("\t")
        indexes = {name: j for j, name in enumerate(fields[9:], 9)}
        if len(indexes) != len(fields) - 9:
            raise ValueError("Duplicate query samples")
        outputs = []
        for folder, ids in batches:
            if set(ids) - indexes.keys():
                raise ValueError("Query VCF lacks eligible family members")
            out = stack.enter_context(gzip.open(folder / "subset.vcf.gz", "wt", compresslevel=1))
            print("##fileformat=VCFv4.2", file=out)
            print(*fields[:9], *ids, sep="\t", file=out)
            outputs.append((out, [indexes[s] for s in ids]))
        for line in f:
            row = line.rstrip("\r\n").split("\t")
            if len(row) != len(fields):
                raise ValueError("Malformed variant in query VCF")
            fixed = "\t".join(row[:9])
            for dest, indices in outputs:
                dest.write(fixed + "\t" + "\t".join(row[j] for j in indices) + "\n")


def _manifest(vcf):
    with _open(vcf) as f:
        for line in f:
            if not line.startswith("#"):
                chrom, pos, _, ref, alt, _ = line.split("\t", 5)
                yield chrom, pos, ref, alt


def _grid(path):
    grid = {}
    for r in _rows(path, "chrom pos cm"):
        key, cm = r["chrom"], float(r["cm"])
        pos = int(r["pos"])
        if key not in grid:
            grid[key] = dict(n=1, first=pos, last=pos, first_cm=cm, last_cm=cm, max_gap_cm=0.)
            continue
        g = grid[key]
        g["n"] += 1
        g["max_gap_cm"] = max(g["max_gap_cm"], cm - g["last_cm"])
        g.update(last=pos, last_cm=cm)
    return grid


def _training(root, out, method, dot):
    grid = out / "grid"
    grid.mkdir()
    if method == "learn":
        ids = (root / "unrelated.txt").read_text().splitlines()
        if len(ids) < 30 or not all(ids) or len(set(ids)) != len(ids):
            raise ValueError("Supply >=30 unique unrelated training IDs")
        source = _vcf(root, "train")
        (grid / "unrelated.txt").write_text("\n".join(ids) + "\n")
    else:
        with (root / "reference.tsv").open() as stream:
            donors = [line.split() for line in stream]
        if any(len(row) != 2 for row in donors):
            raise ValueError("Expected two columns in reference.tsv, no header")
        ids = [row[0] for row in donors]
        if len(set(ids)) != len(ids) or len({r[1] for r in donors}) < 2:
            raise ValueError("Need distinct donor samples and multiple reference panels")
        source = _vcf(root, "reference")
    if set(ids).intersection((out / "roster" / "ids.txt").read_text().splitlines()):
        raise ValueError("Training and family samples overlap")
    _prepare_vcf(source, root / "markers.tsv", root / "map.tsv", [], ids, grid, allow_dot=dot)
    _table(grid / "markers.tsv", ["chrom", "pos", "ref", "alt"], _manifest(grid / "phased.vcf"))
    _write(grid / "span.json", _grid(grid / "map.tsv"))


def plan(root, out, method, people, allow_dot):
    pedigree(root / "samples.tsv", root / "pairs.tsv", out / "roster")
    _training(root, out, method, allow_dot)
    rows = list(_rows(out / "roster" / "families.tsv", "family child parent1 parent2 y"))
    batches = []
    for i, (records, ids) in enumerate(_batches(rows, people), 1):
        folder = out / "batches" / f"{i:05d}"
        folder.mkdir(parents=True)
        _table(folder / "families.tsv", list(rows[0]), (r.values() for r in records))
        (folder / "ids.txt").write_text("\n".join(ids) + "\n")
        batches.append((folder, ids))
    _write(out / "plan.json", dict(method=method, batch_limit=people, batches=len(batches),
                                  sample_counts=[len(ids) for _, ids in batches],
                                  markers=_read(out / "grid" / "span.json")))
    _split(_vcf(root, "raw"), batches)


def prepare_batch(out, folder, allow_dot, minimum, max_error):
    if not 0 < minimum <= 1:
        raise ValueError("The minimum retained fraction must be in (0,1]")
    grid = out / "grid"
    with (folder / "families.tsv").open() as source:
        rows = list(csv.reader(source, delimiter="\t"))[1:]
    ids = (folder / "ids.txt").read_text().splitlines()
    stage = folder / "qc"
    stage.mkdir()
    _prepare_vcf(folder / "subset.vcf.gz", grid / "markers.tsv", grid / "map.tsv", rows, ids,
                 stage, allow_dot=allow_dot, max_error=max_error)
    observed = _grid(stage / "map.tsv")
    expected = _read(grid / "span.json")
    _write(stage / "span.json", observed)
    for c, reference in expected.items():
        found = observed[c]
        span = found["last"] - found["first"]
        genetic = found["last_cm"] - found["first_cm"]
        if (found["n"] < minimum * reference["n"]
                or span < minimum * (reference["last"] - reference["first"])
                or genetic < minimum * (reference["last_cm"] - reference["first_cm"])):
            raise ValueError(f"Too little training grid support in batch {folder.name} chromosome {c}")
    # Released subset is reproducible from the original input. Retain the audit,
    # corrected phase, scores and map, avoiding a second full archive of raw GT.
    (folder / "subset.vcf.gz").unlink()


def join(out, sources):
    """Validate the complete, disjoint roster, source key and settings before one fit."""
    roster = {r["child"]: r for r in _rows(out / "roster" / "families.tsv", "family child")}
    plan_data = _read(out / "plan.json")
    if plan_data["method"] == "learn":
        from .phase import digest
        model = _read(out / "model" / "diagnostics.json")
        expected = {k: model[k] for k in ("sources", "generations", "single_prior", "shrink")}
        expected["model_sha256"] = digest(out / "model" / "model.npz")
    seen, rows, metrics, settings = set(), [], [], None
    totals, phase = Counter(), Counter()
    for j in range(1, plan_data["batches"] + 1):
        folder = out / "batches" / f"{j:05d}"
        qc = _read(folder / "qc" / "qc.json")
        ph = _read(folder / "phase" / "phase.json")
        report = _read(folder / "score" / "diagnostics.json")
        match = {k: report[k] for k in ("sources", "weighting", "min_confidence", "min_coverage",
                                         "min_posterior", "switch_rate")}
        if plan_data["method"] == "learn":
            if report.get("learned_projection") != expected:
                raise ValueError("Batch learned projection differs from the fitted model or its settings")
            match["learned_projection"] = expected
        if report["sources"] != sources or (settings is not None and match != settings):
            raise ValueError("Mixed source labels or estimation settings between batches")
        settings = match
        if ph["counts"]["dosage_checks"] != qc["kept"] * plan_data["sample_counts"][j - 1]:
            raise ValueError("Missing dosage checks")
        phase.update({k: n for k, n in ph["counts"].items() if isinstance(n, (int, float))})
        totals.update(report["counts"])
        metrics.append(dict(batch=j, kept=qc["kept"], mendel_errors=qc["incompatible_events"],
                            span=_read(folder / "qc" / "span.json")))
        for r in _rows(folder / "score" / "scores.tsv", "family child"):
            c = r["child"]
            if (c in seen or c not in roster or not roster[c].items() <= r.items()
                    or (rows and list(r) != list(rows[0]))):
                raise ValueError("Unexpected child, pedigree, phenotype or score columns")
            rows.append(r)
            seen.add(c)
    if seen != roster.keys():
        raise ValueError("Incomplete batch roster")
    _table(out / "scores.tsv", list(rows[0]), (r.values() for r in rows))
    homogeneous = sum(any(r["x_" + a] and float(r["x_" + a]) >= .99 for a in sources) for r in rows)
    for counts in (phase, totals):
        counts["marker_batch_records"] = counts.pop("markers", 0)
    _write(out / "diagnostics.json", dict(settings=settings, per_batch=metrics, phase_counts=dict(phase),
                                          score_counts=dict(totals), children=len(rows),
                                          children_with_one_fraction_ge_99pct=homogeneous))


def audit_demo(out):
    """Evaluate original copy labels on known transmissions only after fitting."""
    truth = {(r["chrom"], r["pos"], r["child"]): int(r["hap"])
             for r in _rows(out / "input" / "truth_origins.tsv", "chrom pos child hap")}
    total = len(truth)
    changed = called = correct = 0
    for folder in sorted((out / "batches").iterdir()):
        for r in _rows(folder / "phase" / "orientation.tsv", "chrom pos child hap"):
            target = truth.pop((r["chrom"], r["pos"], r["child"]))
            if r["child"].endswith("_C1") and int(r["pos"]) > 50_000_000:
                target = 3 - target
                changed += 1
            if r["hap"] != "0":
                called += 1
                correct += int(r["hap"]) == target
    if truth:
        raise ValueError("Incomplete simulated validation grid")
    _write(out / "validation.json", dict(typed_child_sites=total, introduced_swapped_sites=changed,
                                         called=called, correct=correct, coverage=called / total,
                                         accuracy=correct / called if called else None))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    commands = ap.add_subparsers(dest="action", required=True)
    for command in ("demo", "plan", "prepare", "join", "audit-demo"):
        opt = commands.add_parser(command)
        opt.add_argument("--out", type=Path, required=True)
        if command == "plan":
            opt.add_argument("--input", type=Path, required=True)
            opt.add_argument("--method", choices=("learn", "flare"), required=True)
            opt.add_argument("--people", type=int, required=True)
        if command in ("plan", "prepare"):
            opt.add_argument("--allow-dot", action="store_true")
        if command == "prepare":
            opt.add_argument("--batch", type=Path, required=True)
            opt.add_argument("--minimum", type=float, default=.9)
            opt.add_argument("--max-error", type=float, default=.005)
        if command == "join":
            opt.add_argument("--sources", nargs="+", required=True)
    args = ap.parse_args(argv)
    if args.action == "demo":
        demo(args.out)
    elif args.action == "audit-demo":
        audit_demo(args.out)
    elif args.action == "plan":
        plan(args.input, args.out, args.method, args.people, args.allow_dot)
    elif args.action == "prepare":
        prepare_batch(args.out, args.batch, args.allow_dot, args.minimum, args.max_error)
    else:
        join(args.out, args.sources)
