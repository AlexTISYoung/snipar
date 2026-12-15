"""Inventory a wide phenotype file and select traits and pairs before GRDR.

The local screen packs observed and case indicators for each eligible offspring. A measured
person counts once. Genotyped relatives without phenotypes remain available
to construct the family reference. No phenotype or person-level mask is saved.
"""

import argparse
import csv
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import json
import math
from pathlib import Path
import tempfile

import numpy as np

from . import rdr, rdr_inputs, rdr_ibd, rdr_plan
from .rdr_rg_cli import _names
from .rdr_snp_matrices import FamilyRoster


def _packed_columns(matrix, columns):
    # Transpose in small batches without expanding the full boolean matrix.
    masks = np.zeros((columns, (len(matrix) + 7) // 8), np.uint8)
    for i in range(0, len(matrix), 2048):
        part = np.unpackbits(matrix[i : i + 2048], axis=1, count=columns)
        packed = np.packbits(part, axis=0)
        masks[:, i // 8 : i // 8 + len(packed)] = packed.T
    return masks


def _read(args, ids, *, on_row=None):
    """Read once. Unknown labels must not silently become missing phenotypes."""
    lookup = {k: i for i, k in enumerate(ids)}
    seen = set()
    missing = rdr.MISSING

    def number(x, line, title):
        if x in missing:
            return np.nan
        try:
            value = float(x)
            if np.isfinite(value):
                return value
        except ValueError:
            pass
        raise ValueError(f"Expected numeric values in {title} on phenotype line {line}")

    with rdr_inputs.phenotype_table(args.phenotypes, args.covariates, **rdr_inputs.sample_options(args)) as rows:
        header = _names(next(rows, []), "phenotype header")
        columns = {k: i for i, k in enumerate(header)}
        fixed = _names(["id", *args.covariates], "covariates")
        if not set(fixed).issubset(columns):
            raise ValueError("Missing id or requested covariates in phenotype header")
        eligible = [k for k in header if k not in fixed]
        names = eligible if args.traits is None else _names(args.traits, "traits")
        if not names or not set(names).issubset(eligible):
            raise ValueError("Select numeric traits distinct from id and covariates")
        if any(name[0] in "-+=@" for name in names):
            raise ValueError("Use trait names that do not start with -, +, = or @ in local TSVs")
        n = len(names)
        measured = np.zeros((len(ids), (n + 7) // 8), np.uint8)
        affected = None if args.no_pairs else np.zeros_like(measured)
        minimum = np.full(n, np.inf)
        maximum = np.full(n, -np.inf)
        binary = np.ones(n, bool)
        cases = np.zeros(n, np.int64)
        many_levels = np.zeros(n, dtype=bool)
        index = [columns[name] for name in names]
        for line, row in enumerate(rows, 2):
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(f"Wrong field count on phenotype line {line}")
            pos = lookup.get(row[columns["id"]])
            if pos is None:
                continue
            if pos in seen:
                raise ValueError(f"Duplicate participant on phenotype line {line}")
            seen.add(pos)
            fixed_values = [number(row[columns[t]], line, t) for t in args.covariates]
            if not all(map(math.isfinite, fixed_values)):
                continue
            v = np.array([number(row[k], line, name) for k, name in zip(index, names)])
            valid = np.isfinite(v)
            many_levels |= valid & (minimum < maximum) & (v != minimum) & (v != maximum)
            np.fmin(minimum, v, out=minimum)
            np.fmax(maximum, v, out=maximum)
            binary &= (~valid) | (v == 1) | (v == 0)
            cases += v == 1
            if affected is not None:
                affected[pos] = np.packbits(v == 1)
            measured[pos] = np.packbits(valid)
            if on_row is not None:
                on_row(pos, fixed_values, v)
    masks = _packed_columns(measured, n)
    del measured
    # Only 0/1 columns need a second mask after reading the file.
    case_masks = {}
    if affected is not None and np.any(binary):
        for k in np.flatnonzero(binary):
            case_masks[k] = np.packbits(affected[:, k // 8] & (128 >> int(k % 8)) != 0)
    varies = minimum < maximum
    return names, masks, varies, binary, cases, case_masks, varies & ~many_levels & ~binary


def _family_products(measured, sizes, parents, skip, rho):
    """Vectorized equivalent of plan's family sums for distinct observation masks."""
    m = np.maximum(measured, 1)
    w = (m - 1) / (2 * (1 - rho))

    def weighted(p):
        t = w + (0.5 - (2 - p) * m / (4 * sizes)) / (1 + (m - 1) * rho)
        return np.where(measured > 0, t, 0.0)

    def pairs(t):
        if np.count_nonzero(t) < 2:
            return 0.0
        value = ((t.sum()) ** 2 - t @ t) / 2
        if len(skip):
            value -= t[skip[:, 0]] @ t[skip[:, 1]]
            if value < 1.0e-8:
                # Distinguish cancellation on a fully excluded graph.
                positive = t > 0
                n = int(positive.sum())
                if n * (n - 1) // 2 == np.sum(positive[skip[:, 0]] & positive[skip[:, 1]]):
                    return 0.0
        return max(0.0, float(value))

    return dict(
        measured_siblings=pairs(w),
        genotyped_siblings=pairs(weighted(0)),
        no_one_parent_phase=pairs(weighted(np.where(parents == 1, 0, parents))),
        complete_one_parent_phase=pairs(weighted(parents)),
    )


def _summarizer(args, roster):
    names = roster.family[roster.family_starts]
    index = {k: i for i, k in enumerate(names)}
    skip = np.array(
        [(index[f], index[g]) for f, g in roster.exclusions if f in index and g in index], int
    ).reshape(-1, 2)
    parents = roster.typed_parent_counts
    sizes = roster.family_sizes
    rho = args.sib_correlation

    @lru_cache(maxsize=128)
    def summarize(bits):
        measured = np.unpackbits(np.frombuffer(bits, np.uint8), count=len(roster.ids))
        m = np.add.reduceat(measured, roster.family_starts, dtype=np.int64)
        n = int(m.sum())
        levels = [int(m[parents == p].sum()) for p in (0, 1, 2)]
        assert sum(levels) == n
        products = _family_products(m, sizes, parents, skip, rho)
        current = products["complete_one_parent_phase"]
        within = rdr_plan.sibling_information(m.tolist(), rho, args.sibling_ibd_sd)
        info = within["null_information"]
        result = dict(
            n=n,
            families=int((m > 0).sum()),
            S=levels[0],
            D=levels[1],
            T=levels[2],
            sibling_pairs=within["measured_pairs"],
            contrasts=int(n - (m > 0).sum()),
            bytes_one_contrast_array=8 * (n - int((m > 0).sum())) ** 2,
            bytes_one_trio_array=8 * levels[2] ** 2,
            within_information=info,
            within_ibd_se=within["approximate_null_se"],
            products_siblings=products["measured_siblings"],
            products_with_references=products["genotyped_siblings"],
            products_without_duo_phase=products["no_one_parent_phase"],
            products=current,
            products_rho0=_family_products(m, sizes, parents, skip, 0.0)["complete_one_parent_phase"],
            snp_se=math.sqrt(args.effective_markers / current)
            if current and args.effective_markers
            else None,
            between_ibd_information=None,
            ibd_se=None,
            ibd_se_without_duo_phase=None,
        )
        if args.ibd_information_per_million is not None:
            d = rdr_plan.ibd_planning(info, products, args.ibd_information_per_million)["designs"]
            full = d["complete_one_parent_phase"]
            result.update(
                between_ibd_information=full["between_information"],
                ibd_se=full["approximate_null_se"],
                ibd_se_without_duo_phase=d["no_one_parent_phase"]["approximate_null_se"],
            )
        return result

    return summarize


def family_roster(args):
    typed = list(rdr_inputs.participant_ids(args.genotyped))
    if len(typed) != len(set(typed)) or set(typed) & rdr_ibd.MISSING:
        raise ValueError("Missing or duplicate genotype IDs")
    return FamilyRoster(typed, args.pedigree)


def input_digests(args):
    """Identify local inputs without embedding paths or participant identifiers."""
    from hashlib import file_digest

    result = {}
    for key in ("pedigree", "genotyped", "phenotypes", "keep", "covar"):
        if getattr(args, key, None) is None:
            continue
        with Path(getattr(args, key)).open("rb") as handle:
            result[key] = file_digest(handle, "sha256").hexdigest()
    return result


def screen(args, stage):
    if args.min_cases < 0:
        raise ValueError("--min-cases must be nonnegative")
    if args.min_n < 1:
        raise ValueError("--min-n must be positive")
    if args.min_pair_n is None:
        args.min_pair_n = args.min_n
    if args.min_pair_n < 1:
        raise ValueError("--min-pair-n must be positive")
    if args.effective_markers is not None and not (1 <= args.effective_markers < math.inf):
        raise ValueError("--effective-markers must be finite and at least 1")
    rdr_plan.sibling_information([], args.sib_correlation, args.sibling_ibd_sd)
    roster = family_roster(args)
    # Before phasing we retain all potentially informative offspring. The
    # two bounds on family products show the sensitivity to one-parent phase.
    names, bits, varies, binary, cases, case_masks, ambiguous = _read(args, roster.ids)
    stats = _summarizer(args, roster)
    selected = []
    with (stage / "traits.tsv").open("w", newline="") as f:
        for i, t in enumerate(names):
            d = stats(bits[i].tobytes())
            ncase = int(cases[i]) if binary[i] and d["n"] else None
            status = "eligible"
            if d["n"] < args.min_n:
                status = "below_minimum"
            elif not varies[i]:
                status = "constant"
            elif args.min_cases and ambiguous[i]:
                status = "check_binary_coding"
            elif ncase is not None and ncase < args.min_cases:
                status = "below_case_minimum"
            row = dict(
                trait=t, status=status, cases=ncase, controls=None if ncase is None else d["n"] - ncase, **d
            )
            if i == 0:
                w = csv.DictWriter(f, fieldnames=list(row), delimiter="\t", lineterminator="\n")
                w.writeheader()
            w.writerow(row)
            if status == "eligible":
                selected.append(i)
    (stage / "eligible_traits.txt").write_text("".join(names[i] + "\n" for i in selected))
    count = excluded_cases = 0
    if not args.no_pairs:
        # Pairs are eligible only if both traits pass individually. Require
        # overlap before computing information sums for a new observation mask.
        with (stage / "pairs.tsv").open("w", newline="") as f, (stage / "intersections.tsv").open(
            "w", newline=""
        ) as g:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["trait1", "trait2"])
            detail = csv.DictWriter(
                g,
                fieldnames=["trait1", "trait2", "cases1", "controls1", "cases2", "controls2", *d],
                delimiter="\t",
                lineterminator="\n",
            )
            detail.writeheader()
            popcount = np.unpackbits(np.arange(256, dtype=np.uint8)[:, None], axis=1).sum(
                axis=1, dtype=np.uint8
            )
            for i, j in combinations(selected, 2):
                both = bits[i] & bits[j]
                n = int(popcount[both].sum())
                if n < args.min_pair_n:
                    continue
                counts = {}
                for side, k in enumerate((i, j), 1):
                    if binary[k]:
                        affected = int(popcount[case_masks[k] & both].sum())
                        if affected < max(args.min_cases, 1) or affected == n:
                            excluded_cases += 1
                            break
                        counts[f"cases{side}"] = affected
                        counts[f"controls{side}"] = n - affected
                else:
                    detail.writerow(
                        dict(trait1=names[i], trait2=names[j], **counts, **stats(both.tobytes()))
                    )
                    writer.writerow([names[i], names[j]])
                    count += 1
    return dict(
        traits=len(names),
        input_sha256=input_digests(args),
        eligible=len(selected),
        pairs=count,
        pairs_screened=not args.no_pairs,
        min_n=args.min_n,
        min_pair_n=args.min_pair_n,
        min_cases=args.min_cases,
        pairs_removed_for_case_counts=excluded_cases,
        sibling_correlation=args.sib_correlation,
        sibling_ibd_sd=args.sibling_ibd_sd,
        ibd_information_per_million=args.ibd_information_per_million,
        effective_markers=args.effective_markers,
        genotyped_people=len(roster.samples),
        all_genotyped_offspring=len(roster.ids),
        covariates=args.covariates,
        packed_pair_bytes_upper_bound=25 * len(roster.ids) * (len(roster.ids) - 1) // 2,
        marker_bytes_per_bin=8 * len(roster.ids) ** 2,
        model="Local pre-phase planning only. Projected SEs assume complete transmissions and weak effects. Recheck eligible rosters after phasing and QC. Keep local.",
    )


def main(argv=None):
    p = argparse.ArgumentParser(prog="snipar-rdr screen", description=__doc__)
    p.add_argument("--phenotypes", "--phenofile", required=True, type=Path)
    for field in ("pedigree", "genotyped", "out"):
        p.add_argument("--" + field, type=Path, required=True)
    p.add_argument("--pheno", "--traits", "--phen", dest="traits", nargs="+", help="Default: all non-covariate phenotype columns except id")
    rdr_inputs.add_sample_options(p)
    p.add_argument("--covariates", nargs="*", default=[])
    p.add_argument(
        "--min-n",
        type=int,
        default=5000,
        help="Minimum distinct eligible offspring per trait (default 5000)",
    )
    p.add_argument(
        "--min-pair-n",
        type=int,
        help="Required intersection for two eligible traits (default --min-n)",
    )
    p.add_argument(
        "--min-cases",
        type=int,
        default=0,
        help="Minimum cases for each 0/1 outcome, including each intersection. "
        "Use 1000 for the GRDR collaboration. Both cases and controls must be present.",
    )
    p.add_argument("--no-pairs", action="store_true", help="Only count individual traits")
    p.add_argument("--sib-correlation", type=float, default=0.30)
    p.add_argument("--sibling-ibd-sd", type=float, default=0.037)
    p.add_argument(
        "--effective-markers", type=float, help="Optional effective count for one marker component"
    )
    p.add_argument(
        "--ibd-information-per-million",
        type=float,
        help="Optional calibration of between-family IBD information per million weighted family products",
    )
    args = rdr_inputs.resolve_columns(p.parse_args(argv))
    try:
        if args.out.exists():
            raise ValueError("Choose a new --out directory")
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=args.out.parent) as temp:
            stage = Path(temp) / "screen"
            stage.mkdir()
            summary = screen(args, stage)
            (stage / "screen.json").write_text(json.dumps(summary, allow_nan=False, indent=2) + "\n")
            stage.rename(args.out)
        print(
            f"Selected {summary['eligible']} of {summary['traits']} traits and {summary['pairs']} pairs for local review."
        )
    except (OSError, ValueError, csv.Error) as exc:
        p.error(str(exc))
