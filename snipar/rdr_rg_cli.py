"""Batch marker segregation covariances and correlations using the stored K and Q."""
import argparse
import csv
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
import tempfile
import sys

import numpy as np

from . import rdr, rdr_inputs, rdr_rg, rdr_snp_fit as snp


def _names(values, field):
    if len(set(values)) != len(values) or any(
        not v.strip() or v != v.strip() or any(c in v for c in "\t\r\n") for v in values
    ):
        raise ValueError(f"Empty or duplicate names in {field}")
    return list(values)


def _open(path):
    return (gzip.open if str(path).endswith(".gz") else open)(path, "rt", newline="")


def selection(columns, covariates, traits=None, pairs=None):
    """Select traits in column order or in the submitted list order."""
    columns = _names(columns, "phenotype header")
    covariates = _names(covariates, "covariates")
    if "id" not in columns or "id" in covariates or set(covariates) - set(columns):
        raise ValueError("Missing id or requested covariates in phenotype header")
    eligible = [c for c in columns if c != "id" and c not in covariates]
    if pairs is None:
        names = eligible if traits is None else _names(traits, "traits")
        requested = list(combinations(range(len(names)), 2))
    else:
        if traits is not None:
            raise ValueError("Select a trait list or a pairs file, not both")
        names = list(dict.fromkeys(v for pair in pairs for v in pair))
        index = {name: i for i, name in enumerate(names)}
        requested, seen = [], set()
        for pair in pairs:
            if len(pair) != 2 or len(set(pair)) < 2 or frozenset(pair) in seen:
                raise ValueError("Each requested trait pair must be distinct and appear once")
            requested.append(tuple(index[c] for c in pair))
            seen.add(frozenset(pair))
    if not requested or not set(names).issubset(eligible):
        raise ValueError("Specify at least two phenotype columns distinct from id and covariates")
    return names, requested


def load_outcomes(path, ids, covariates, traits=None, pairs=None, **options):
    """Read a wide phenotype file once, handling missing values trait by trait."""
    lookup = {t: i for i, t in enumerate(ids)}
    seen = set()
    with rdr_inputs.phenotype_table(path, covariates, **options) as rows:
        header = next(rows, [])
        names, request = selection(header, covariates, traits, pairs)
        positions = [header.index(c) for c in [*names, *covariates]]
        key = header.index("id")
        values = np.full((len(ids), len(positions)), np.nan)
        for line, row in enumerate(rows, 2):
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"Wrong field count on phenotype line {line}")
            person = row[key]
            if person not in lookup:
                continue
            if person in seen:
                raise ValueError(f"Repeated participant on phenotype line {line}")
            seen.add(person)
            for j, col in enumerate(positions):
                s = row[col]
                if s in rdr.MISSING or s == "NaN":
                    continue
                try:
                    a = float(s)
                    if not np.isfinite(a):
                        raise ValueError
                except ValueError:
                    raise ValueError(
                        f"Expected finite numbers or NA in {header[col]}, line {line}"
                    ) from None
                values[lookup[person], j] = a
    return names, request, values[:, : len(names)], values[:, len(names) :]


def groups(y, x, request, *, complete=False):
    """Yield one roster and its pairs at a time, with no identifiers in reports."""
    valid = np.isfinite(y) & np.isfinite(x).all(axis=1)[:, None]
    if complete:
        yield np.flatnonzero(valid.all(axis=1)), request
        return
    patterns = {}
    for i, j in request:
        # Only one bit per participant in a transient mask. Hashes are used
        # solely for grouping. Check the actual masks before reuse.
        mask = valid[:, i] & valid[:, j]
        key = hashlib.sha256(np.packbits(mask)).digest()
        patterns.setdefault(key, []).append((i, j))
    for pairs in patterns.values():
        a, b = pairs[0]
        mask = valid[:, a] & valid[:, b]
        if any(not np.array_equal(mask, valid[:, i] & valid[:, j]) for i, j in pairs[1:]):
            raise ArithmeticError("Inconsistent trait mask")
        yield np.flatnonzero(mask), pairs


def batch(
    y,
    x,
    families,
    bins,
    order,
    excluded,
    names,
    request,
    *,
    complete=False,
    provider=None,
    strict=False,
    checkpoints=None,
    conversion=None,
    **options,
):
    """Yield aggregated estimates per unique roster, permitting incremental saves."""
    families, order = np.asarray(families), np.asarray(order)
    y, x = np.asarray(y, float), np.asarray(x, float)
    if (
        y.ndim != 2
        or len(names) != y.shape[1]
        or x.ndim != 2
        or len(x) != len(y)
        or families.shape != (len(y),)
        or order.shape != (len(y),)
    ):
        raise ValueError("Misaligned trait or family inputs")
    for group, (rows, pairs) in enumerate(groups(y, x, request, complete=complete), 1):
        if checkpoints is not None:
            prior = checkpoints.restore(group, len(rows), [(names[a], names[b]) for a, b in pairs])
            if prior is not None:
                print(f"Reusing completed roster {group}", flush=True)
                yield prior
                continue
        active = list(dict.fromkeys(t for pair in pairs for t in pair))
        missing = []
        if len(rows) <= x.shape[1] + 1:
            missing = active
        else:
            xx = np.column_stack((np.ones(len(rows)), x[rows]))
            values = y[np.ix_(rows, active)]
            e = values - xx @ np.linalg.lstsq(xx, values, rcond=None)[0]
            zero = np.sqrt(np.mean(e**2, axis=0)) <= np.max(np.abs(values), axis=0) * 1.0e-12
            missing = [i for i, z in zip(active, zero) if z]
        # A residualized binary trait can vary even when the intersection
        # contains no cases or no controls. It cannot identify liability.
        if conversion and conversion[1]:
            for t in active:
                if names[t] in conversion[2] and t not in missing:
                    status = y[rows, t] > 0
                    if not status.any() or status.all():
                        missing.append(t)
        usable = [t for t in active if t not in missing]
        ix = {t: j for j, t in enumerate(usable)}
        good = [(a, b) for a, b in pairs if a in ix and b in ix]
        dropped = [
            dict(
                trait1=names[a],
                trait2=names[b],
                n=len(rows),
                reason="insufficient observations, cases or controls, or constant residual",
            )
            for a, b in pairs
            if a not in ix or b not in ix
        ]
        if dropped and strict:
            raise ValueError("Insufficient observations or constant residual for a requested pair")
        if not good:
            summary = dict(group=group, n=len(rows), omitted=dropped)
            if checkpoints is not None:
                checkpoints.save([], summary)
            yield [], summary
            continue
        y0 = y[np.ix_(rows, usable)]
        ibd = None if provider is None else provider(rows, y0[:, 0], x[rows], families[rows])
        if conversion is not None:
            options["liability"] = conversion[0] is not None and any(
                names[t] in conversion[2] for t in usable
            )
        bank = rdr_rg.prepare(y0, x[rows], families[rows], bins, order[rows], excluded, ibd=ibd, **options)
        results = bank.pairs([(ix[i], ix[j]) for i, j in good])
        roster = dict(
            group=group, n=len(rows), families=bank.qc["families"], sibling_pairs=bank.qc["sibling_pairs"]
        )
        records = [
            dict(trait1=names[i], trait2=names[j], **roster, **v) for (i, j), v in zip(good, results)
        ]
        if conversion is not None:
            from .rdr_liability_pairs import apply

            apply(records, [names[i] for i in usable], y0, x[rows], families[rows], bank, conversion)
        summary = dict(group=group, **bank.qc, pairs=len(records), omitted=dropped)
        if checkpoints is not None:
            checkpoints.save(records, summary)
        yield records, summary
        del bank, ibd


def run(args):
    path = Path(args.out)
    if path.exists():
        raise FileExistsError("Choose a new --out directory")
    if bool(args.design) != bool(args.grm):
        raise ValueError("For an IBD equation specify both --design and --grm")
    root = Path(args.matrices)
    metadata, ids, fam, blocks, bins = snp.load_bundle(root)
    excluded = snp.validated_exclusions(root, metadata, ids, fam, blocks)
    pairs = None
    if args.pairs:
        with _open(args.pairs) as f:
            reader = csv.reader(f, delimiter="\t")
            if next(reader, []) != ["trait1", "trait2"]:
                raise ValueError("Use a tab-separated pairs file with header trait1, trait2")
            pairs = [r for r in reader if r]
    names, request, y, x = load_outcomes(args.phenotypes, ids, args.covariates, args.traits, pairs, **rdr_inputs.sample_options(args))

    from . import rdr_liability

    meta = rdr_liability.scale_info(args.phenotypes)
    raw_cases = (
        set(meta.get("binary_traits", ()))
        if meta
        else {key for j, key in enumerate(names) if rdr_liability.raw_binary(y[np.isfinite(y[:, j]), j])}
    )
    binary = set(names) & raw_cases
    assigned = None
    if not getattr(args, "no_liability", False):
        assigned = rdr_liability.read_prevalences(getattr(args, "population_prevalences", None))
        if (set(assigned) & set(names)) - binary:
            raise ValueError("Supply population prevalences for 0/1 traits only")
        if assigned and binary - set(assigned):
            print(
                "Using analysis case fractions for unlisted outcomes: "
                + ", ".join(sorted(binary - set(assigned))),
                file=sys.stderr,
            )
    conversion = (assigned, meta, binary) if binary else None

    def indices(columns):
        if not set(columns).issubset(args.covariates) or len(set(columns)) != len(columns):
            raise ValueError("Variance and distance covariates must be distinct members of --covariates")
        return tuple(args.covariates.index(c) for c in columns)

    checkpoints = None
    if args.checkpoint_dir:
        from .rdr_rg_resume import Checkpoints, signature

        if (
            Path(args.checkpoint_dir).resolve() == path.resolve()
            or path.resolve() in Path(args.checkpoint_dir).resolve().parents
        ):
            raise ValueError("Keep --checkpoint-dir separate from --out")
        print("Checking input and software fingerprints for local restart", flush=True)
        checkpoints = Checkpoints(args.checkpoint_dir, signature(args, root, metadata))
    provider = None
    if args.design:
        from .rdr_snp_ibd import IBDAnchor

        anchor = IBDAnchor(args.design, args.grm, compressed_working_gram=True)
        # Validate only people in a requested complete pair, including covariates.
        # A user may supply more phenotype columns than are analyzed together.
        eligible = np.zeros(len(ids), dtype=bool)
        for rows, _ in groups(y, x, request, complete=args.complete_cases):
            eligible[rows] = True
        anchor.validate_roster(ids[eligible], fam[eligible], blocks[eligible])

        def provider(rows, yy, xx, groups):
            return anchor.for_roster(ids[rows], yy, xx, groups, lazy=True)[:2]

    summaries, reports = [], []
    results = batch(
        y,
        x,
        fam,
        bins,
        np.arange(len(ids)),
        excluded,
        names,
        request,
        complete=args.complete_cases,
        provider=provider,
        strict=args.strict,
        checkpoints=checkpoints,
        conversion=conversion,
        target=args.target,
        tile_mib=args.tile_mib,
        probes=args.trace_probes,
        seed=args.seed,
        buffer_mib=args.probe_buffer_mib,
        distance_columns=indices(args.distance_covariates),
        variance_columns=indices(args.variance_covariates),
        between_only=args.between_only,
    )
    for result, qc in results:
        summaries.extend(result)
        reports.append(qc)
        print(f"Roster {qc['group']} analyzed {len(result)} pairs in {qc['n']} participants", flush=True)
    if not summaries:
        raise ValueError("No requested pair has estimable adjusted phenotypes")
    rank = {(names[i], names[j]): z for z, (i, j) in enumerate(request)}
    summaries.sort(key=lambda r: rank[r["trait1"], r["trait2"]])
    from .rdr_liability_pairs import align_columns

    align_columns(summaries)
    dropped = [r for qc in reports for r in qc["omitted"]]
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent, prefix=".snp-rg-") as temp:
        stage = Path(temp) / "results"
        stage.mkdir()
        snp.write_table(stage / "correlations.tsv", summaries)
        if dropped:
            snp.write_table(stage / "omitted.tsv", dropped)
        model = dict(
            format="snipar-snp-rg-v1",
            traits=names,
            requested=len(request),
            estimated=len(summaries),
            omitted=len(dropped),
            target=args.target,
            common_roster=args.complete_cases,
            between_only=args.between_only,
            fixed_ibd=bool(args.design),
            covariates=args.covariates,
            distance_covariates=args.distance_covariates,
            variance_covariates=args.variance_covariates,
            markers={item["name"]: int(item["markers"]) for item in metadata["bins"]},
            rosters=reports,
        )
        (stage / "qc.json").write_text(json.dumps(model, indent=2, allow_nan=False) + "\n")
        stage.rename(path)
    print(
        f"Estimated {len(summaries)} of {len(request)} pairs using {len(reports)} rosters. "
        f"Check status and joint limits in {path / 'correlations.tsv'}"
    )


def main(argv=None):
    p = argparse.ArgumentParser(prog="snipar-rdr snp-rg", description=__doc__)
    from .rdr_liability import add_arguments

    add_arguments(p, panel=True)
    p.add_argument("--matrices", required=True, help="existing snp-grm bundle")
    p.add_argument("--phenotypes", "--phenofile", required=True, help="Wide phenotype file with IID, FID IID or id")
    p.add_argument(
        "--covariates", nargs="+", default=[], help="shared adjustment columns, intercept automatic"
    )
    g = p.add_mutually_exclusive_group()
    g.add_argument(
        "--pheno", "--traits", "--phen", dest="traits",
        nargs="+",
        help="analyze all pairs of these columns. Default is every non-covariate except id",
    )
    g.add_argument("--pairs", help="TSV of distinct requested pairs with columns trait1 and trait2")
    p.add_argument(
        "--complete-cases", action="store_true", help="require all selected traits for all pairs"
    )
    p.add_argument(
        "--strict",
        action="store_true",
        help="fail instead of listing pairs with too few or constant observations",
    )
    p.add_argument("--between-only", action="store_true", help="omit within-sibling marker distances")
    p.add_argument(
        "--distance-covariates", nargs="+", default=[], help="sibship-constant distance adjustment"
    )
    p.add_argument(
        "--variance-covariates", nargs="+", default=[], help="sibship-constant residual variance adjustment"
    )
    p.add_argument("--design", help="optional fixed-pilot IBD design, requires --grm")
    p.add_argument("--grm", help="diploid IBD GRM with the same mask as --design")
    p.add_argument(
        "--target",
        default="snp_sum",
        help="snp_sum, snp:BIN, total, residual_ibd, or a reduced matched ibd_only or marker_only fit",
    )
    p.add_argument(
        "--trace-probes",
        type=int,
        help="Trace vectors per roster. Default exact through n=256, then 256. Use 0 for exact.",
    )
    p.add_argument("--seed", type=int, default=1729)
    p.add_argument("--tile-mib", type=int, help="Row tile budget in MiB (automatic, normally up to 512)")
    p.add_argument(
        "--probe-buffer-mib",
        type=int,
        help="Separate workspace in MiB for trace vectors (automatic up to 512)",
    )
    p.add_argument(
        "--checkpoint-dir", help="optional local restart directory, verified with SHA-256 of all inputs"
    )
    p.add_argument("--out", required=True, help="new output directory for correlations.tsv and qc.json")
    rdr_inputs.add_sample_options(p)
    run(rdr_inputs.resolve_columns(p.parse_args(argv)))
