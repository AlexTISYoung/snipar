"""Conservative pedigree selection and streamed VCF preparation for WFAdmix."""

import argparse
import csv
import gzip
import json
import math
import sys
from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

FIELDS = "family child parent1 parent2 role1 role2 y".split()
AUTOSOMES = {str(x) for x in range(1, 23)}
ANCESTRY = ("EAS", "AMR", "EUR", "AFR", "SAS")


def _open(path):
    return (gzip.open if str(path).endswith((".gz", ".bgz")) else open)(path, "rt")


def _vcf(root, stem):
    choices = [p for p in [root / (stem + suffix) for suffix in (".vcf", ".vcf.gz", ".vcf.bgz")]
               if p.is_file()]
    if len(choices) != 1:
        raise ValueError(f"Supply exactly one {stem}.vcf[.gz] under {root}")
    return choices[0]


def _rows(path, columns):
    with _open(path) as f:
        rows = csv.DictReader(f, delimiter="\t")
        missing = set(columns.split()) - set(rows.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        for row in rows:
            if None in row or None in row.values():
                raise ValueError(f"{path}: malformed row {rows.line_num}")
            yield row


def _table(path, fields, records):
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(records)


def _finite(s):
    x = float(s)
    if not math.isfinite(x):
        raise ValueError("Non-finite numeric field")
    return x


def _nuclear(members, samples, edges):
    """Require a single full-sibling clique with identical observed parent sets."""
    offspring = set()
    parents = set()
    sibs = set()
    directed = set()
    for i, j in combinations(sorted(members), 2):
        if (i, j) not in edges:
            continue
        kin, ibd0 = edges[i, j]
        if kin < .177:
            return "additional_relative"
        if kin >= .354:
            return "duplicate_or_mz"
        if ibd0 == "PO" or (isinstance(ibd0, float) and -.05 <= ibd0 <= .04):
            bi, bj = samples[i]["birth_year"], samples[j]["birth_year"]
            if not bi or not bj or not 15 <= abs(int(bi) - int(bj)) <= 60:
                return "uncertain_direction"
            parent, child = (i, j) if int(bi) < int(bj) else (j, i)
            directed.add((parent, child))
            parents.add(parent)
            offspring.add(child)
        elif ibd0 == "FS" or (isinstance(ibd0, float) and .12 <= ibd0 <= .38):
            sibs.add((i, j))
        else:
            return "ambiguous_ibd"
    offspring.update(x for pair in sibs for x in pair)
    if (offspring & parents or len(parents) > 2 or
            len(sibs) != len(offspring) * (len(offspring) - 1) // 2 or
            len(directed) != len(parents) * len(offspring)):
        return "non_nuclear_or_incomplete"
    parent_ids = sorted(parents)
    roles = [samples[p]["role"] for p in parent_ids]
    if len(roles) == 2 and roles[0] == roles[1] != "unknown":
        return "conflicting_roles"
    children = [c for c in sorted(offspring) if samples[c]["y"]]
    if not children or (not parents and len(children) < 2):
        return "missing_phenotype"
    fid = f"fam_{min(offspring)}"
    padding = [""] * (2 - len(parents))
    return [[fid, child, *parent_ids, *padding, *roles, *padding, samples[child]["y"]]
            for child in children]


def pedigree(samples_path, pairs_path, out, available=None):
    """Use all supplied edges over 0.1 to avoid splitting related clusters."""
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    samples = {}
    for row in _rows(samples_path, "id birth_year role pass_qc y"):
        ident = row["id"]
        if not ident or any(c.isspace() for c in ident) or ident in samples:
            raise ValueError("Invalid or duplicate sample ID")
        if row["role"] not in ("mother", "father", "unknown") or row["pass_qc"] not in ("0", "1"):
            raise ValueError("Invalid role or sample QC")
        if row["y"]:
            _finite(row["y"])
        samples[ident] = row
    graph = defaultdict(set)
    edges = {}
    excluded = Counter()
    for row in _rows(pairs_path, "i.s j.s kin ibd0"):
        i, j = sorted((row["i.s"], row["j.s"]))
        kin = _finite(row["kin"])
        if i == j or (i, j) in edges:
            raise ValueError("Self pair or duplicate pair")
        if kin <= .1:
            continue
        if any(x not in samples or samples[x]["pass_qc"] == "0" for x in (i, j)):
            excluded["pair_failed_qc_or_unavailable"] += 1
            continue
        if row.get("king"):
            if row["ibd0"] or row["king"] not in ("PO", "FS", "Dup/MZ"):
                raise ValueError("Use a verified KING type or measured IBD0, never both")
            edges[i, j] = (kin, row["king"])
        else:
            edges[i, j] = (kin, _finite(row["ibd0"]) if row["ibd0"] else None)
        graph[i].add(j)
        graph[j].add(i)
    families, seen = [], set()
    for seed in sorted(graph):
        if seed in seen:
            continue
        members, stack = set(), [seed]
        while stack:
            node = stack.pop()
            if node not in members:
                members.add(node)
                stack.extend(graph[node] - members)
        seen.update(members)
        if any(edges[tuple(sorted((x, y)))][1] is None for x in members for y in graph[x]):
            excluded["component_missing_ibd0"] += 1
            continue
        block = _nuclear(members, samples, edges)
        if isinstance(block, str):
            excluded["component_" + block] += 1
        else:
            families.extend(block)
    report = dict(samples=len(samples), candidate_edges=len(edges), excluded=dict(excluded))
    return _save_roster(families, out, report, available, samples)


def _roster(root, out, vcf, relationships=None, available=None):
    """Select a phenotype-free SNIPar roster or use the screened Workbench graph."""
    if relationships is None or (
            all(getattr(relationships, k, None) is None for k in ("pedigree", "king", "agesex", "keep"))
            and getattr(relationships, "pedigree_nan", "0") == "0"):
        return pedigree(root / "samples.tsv", root / "pairs.tsv", out, available)
    from .native import relationship_rows

    rows = relationship_rows(relationships, vcf)
    families = [[r[k] for k in FIELDS] for r in rows]
    report = dict(source="king" if relationships.king else "pedigree", excluded={},
                  proband_filter=relationships.keep is not None)
    out.mkdir(exist_ok=True, parents=True)
    return _save_roster(families, out, report, available)


def _save_roster(families, out, report, available, samples=None):
    if available is not None:
        # Apply only after classifying the full graph. Dropping an unavailable
        # parent first would change trios into duos and could split families.
        with _open(available) as source:
            permitted = {line.strip() for line in source}
        incomplete = {r[0] for r in families if any(p and p not in permitted for p in r[1:4])}
        report["excluded"]["family_incomplete_coverage"] = len(incomplete)
        families = [r for r in families if r[0] not in incomplete]
    ids = sorted({s for row in families for s in row[1:4] if s})
    report.update(kept_families=len({r[0] for r in families}), kept_people=len(ids),
                  offspring_by_observed_parents=dict(Counter(str(sum(map(bool, r[2:4]))) for r in families)))
    (out / "pedigree.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    if not families:
        raise ValueError("No eligible families. See pedigree.json")
    columns = list(FIELDS)
    for covariate in ("age", "male"):
        if samples is None or covariate not in samples[families[0][1]]:
            continue
        columns.append(covariate)
        for row in families:
            value = samples[row[1]][covariate]
            if value:
                _finite(value)
            row.append(value)
    _table(out / "families.tsv", columns, families)
    (out / "ids.txt").write_text("".join(x + "\n" for x in ids))
    return families, ids


def _chrom(s):
    c = s.removeprefix("chr")
    if c not in AUTOSOMES:
        raise ValueError(f"Expected autosome, got {s}")
    return int(c)


def _interpolator(path):
    maps = defaultdict(lambda: ([], []))
    for row in _rows(path, "chrom pos cm"):
        positions, cms = maps[_chrom(row["chrom"])]
        pos, cm = int(row["pos"]), _finite(row["cm"])
        if pos < 1 or (positions and (pos <= positions[-1] or cm < cms[-1])):
            raise ValueError("Bad map coordinates or order")
        positions.append(pos)
        cms.append(cm)

    def lookup(chrom, pos):
        if chrom not in maps:
            return None
        xs, ys = maps[chrom]
        if pos < xs[0] or pos > xs[-1]:
            return None
        i = bisect_left(xs, pos)
        if xs[i] == pos:
            return ys[i]
        return ys[i - 1] + (ys[i] - ys[i - 1]) * (pos - xs[i - 1]) / (xs[i] - xs[i - 1])

    return lookup


def _snv(ref, alt):
    return ref != alt and len(ref) == len(alt) == 1 and ref in "ACGT" and alt in "ACGT"


def _prepare_vcf(path, markers_path, map_path, families, ids, out, allow_dot=False,
                 source_lai=False, max_error=.005):
    """Stream an autosomal SNP subset, emitting aligned markers and calls."""
    if not 0 <= max_error <= 1:
        raise ValueError("Bad maximum family incompatibility rate")
    lookup = _interpolator(map_path)
    markers = {}
    for row in _rows(markers_path, "chrom pos ref alt"):
        key, alleles = (_chrom(row["chrom"]), int(row["pos"])), (row["ref"], row["alt"])
        if key in markers or key[1] < 1 or not _snv(*alleles):
            raise ValueError("Only one biallelic SNP per manifest position is allowed")
        markers[key] = alleles
    indexes = {s: j for j, s in enumerate(ids)}
    checks = [(row[1], indexes[row[1]], [indexes[p] for p in row[2:4] if p])
              for row in families if row[2]]
    errors, qc, by_chr, span = Counter(), Counter(), Counter(), {}
    accepted_dot = 0
    prev = (0, 0)
    with _open(path) as vcf, (out / "phased.vcf").open("w") as target, (out / "map.tsv").open("w") as mapout:
        for line in vcf:
            if source_lai and line.startswith("##ANCESTRY="):
                entries = line.strip().split("=", 1)[1].strip("<>").split(",")
                codebook = {int(i): label.upper() for label, i in (s.split("=") for s in entries)}
                if codebook != dict(enumerate(ANCESTRY)):
                    raise ValueError("Ancestry header differs from the CDRv9 codebook")
            if line.startswith("#CHROM\t"):
                break
        else:
            raise ValueError("Missing VCF header")
        header = line.rstrip("\r\n").split("\t")
        column = {s: i for i, s in enumerate(header) if i >= 9}
        if len(column) != len(header) - 9 or set(ids) - column.keys():
            raise ValueError("Duplicate VCF IDs or pedigree samples missing from input")
        cols = [column[x] for x in ids]
        print("##fileformat=VCFv4.2", file=target)
        print("##source=WFAdmix_workbench_QC", file=target)
        for chrom in sorted({k[0] for k in markers}):
            print(f"##contig=<ID={chrom}>", file=target)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype">', file=target)
        fmt = ["GT"]
        if source_lai:
            print("##ANCESTRY=<" + ",".join(f"{s}={i}" for i, s in enumerate(ANCESTRY)) + ">",
                  file=target)
            fmt += ["AN1", "AN2"]
            for field in fmt[1:]:
                print(f'##FORMAT=<ID={field},Number=1,Type=Integer,Description="CDRv9 {field}">', file=target)
        print(*header[:9], *ids, sep="\t", file=target)
        print("chrom\tpos\tcm", file=mapout)
        for line in vcf:
            data = line.rstrip("\r\n").split("\t")
            if len(data) != len(header):
                raise ValueError("VCF row width mismatch")
            chrom, pos = _chrom(data[0]), int(data[1])
            key = chrom, pos
            if key <= prev:
                raise ValueError("Sort VCF numerically by chromosome and remove duplicate positions")
            prev = key
            if key not in markers:
                qc["outside_manifest"] += 1
                continue
            if markers[key] != tuple(data[3:5]):
                qc["allele_mismatch"] += 1
                continue
            if data[6] != "PASS" and not (allow_dot and data[6] == "."):
                qc["filtered"] += 1
                continue
            cm = lookup(chrom, pos)
            if cm is None:
                qc["no_map"] += 1
                continue
            fields = data[8].split(":")
            if "PS" in fields:
                raise ValueError("Phase sets require explicit block stitching before preparation")
            use = [fields.index(x) for x in fmt]
            calls = [data[i].split(":") for i in cols]
            if "FT" in fields:
                ft = fields.index("FT")
                if any(len(v) <= ft or v[ft] != "PASS" for v in calls):
                    qc["failed_genotype_filter"] += 1
                    continue
            gt = [v[use[0]] if len(v) > use[0] else "." for v in calls]
            if any(g not in {"0|0", "0|1", "1|0", "1|1"} for g in gt):
                qc["unphased_or_missing"] += 1
                continue
            if source_lai and any(len(v) <= max(use) or v[use[1]] not in {"0","1","2","3","4"}
                                  or v[use[2]] not in {"0","1","2","3","4"} for v in calls):
                raise ValueError("Incomplete or invalid CDRv9 ancestry field")
            incompatible = False
            for child, j, par in checks:
                a, b = gt[j][0], gt[j][2]
                first = gt[par[0]]
                second = gt[par[1]] if len(par) == 2 else "01"
                if not ((a in first and b in second) or (b in first and a in second)):
                    errors[child] += 1
                    incompatible = True
            if incompatible:
                qc["incompatible_site"] += 1
                continue
            accepted_dot += data[6] == "."
            ref, alt = data[3:5]
            print(chrom, pos, f"{chrom}:{pos}:{ref}:{alt}", ref, alt, ".", "PASS", ".", ":".join(fmt),
                  *(":".join(v[k] for k in use) for v in calls), sep="\t", file=target)
            print(chrom, pos, f"{cm:.12g}", sep="\t", file=mapout)
            by_chr[chrom] += 1
            span[chrom] = (span.get(chrom, (cm, cm))[0], cm)
    kept = sum(by_chr.values())
    qc["manifest_absent"] = len(markers) - kept - sum(n for k, n in qc.items() if k != "outside_manifest")
    assessed = kept + qc["incompatible_site"]
    bad = sum(n > max_error * assessed for n in errors.values())
    report = dict(kept=kept, manifest=len(markers), excluded=dict(qc), by_chromosome=dict(by_chr),
                  incompatible_events=sum(errors.values()), max_allowed_error=max_error, failed_children=bad,
                  source_lai=source_lai, allowed_dot_filter=allow_dot, retained_dot_filter=accepted_dot)
    (out / "qc.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    _table(out / "mendel.tsv", ["child", "incompatible", "sites"],
           ((child, errors[child], assessed) for child, _, _ in checks))
    if (bad or not markers or set(by_chr) != {k[0] for k in markers}
            or any(start == end for start, end in span.values())):
        raise ValueError("Excess Mendelian errors or insufficient map span. Review qc.json and mendel.tsv")


def prepare(directory, out, relationships=None, **kwargs):
    root, out = Path(directory), Path(out)
    if out.resolve() == root.resolve():
        raise ValueError("Use a separate output directory to preserve the source map")
    out.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=out) as temp:
        stage = Path(temp)
        try:
            vcf = kwargs.pop("vcf", None) or _vcf(root, "raw")
            families, ids = _roster(root, stage, vcf, relationships, kwargs.pop("available", None))
            _prepare_vcf(vcf, root / "markers.tsv",
                         root / "map.tsv", families, ids, stage, **kwargs)
        except ValueError:
            # Keep failed attempts separate from any previously complete run.
            for name in ("pedigree.json", "qc.json", "mendel.tsv"):
                if (stage / name).exists():
                    (stage / name).replace(out / ("failed_" + name))
            raise
        for path in stage.iterdir():
            path.replace(out / path.name)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "pipeline":
        from .workbench_pipeline import main as pipeline
        return pipeline(argv[1:])
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    for action in ("demo", "pedigree", "prepare"):
        sub = commands.add_parser(action)
        sub.add_argument("--out", type=Path, required=True)
        if action != "demo":
            sub.add_argument("--input", type=Path, required=action == "prepare")
            sub.add_argument("--available", type=Path, help="Require entire analyzed families in this ID list")
        if action == "pedigree":
            from snipar.genotype_cli import add_analysis_pedigree_options
            add_analysis_pedigree_options(sub)
            sub.set_defaults(imp=None)
        if action == "prepare":
            from .native import add_relationships
            add_relationships(sub)
            sub.add_argument("--vcf", type=Path)
            sub.add_argument("--allow-dot", action="store_true", help="Accept FILTER=. on prefiltered release inputs")
            sub.add_argument("--source-lai", action="store_true", help="Keep CDRv9 AN1 and AN2")
            sub.add_argument("--max-error", type=float, default=.005)
    commands.add_parser("pipeline", help="Stages used by workbench_pipeline.sh")
    args = parser.parse_args(argv)
    if args.action == "demo":
        from .workbench_demo import generate
        generate(args.out)
        prepare(args.out, args.out / "prepared")
    elif args.action == "pedigree":
        if args.king or args.agesex or args.pedigree:
            from snipar.genotype_cli import load_analysis_pedigree
            if args.input or args.available:
                parser.error("Use --input and --available only for the screened Workbench graph")
            ped, excluded = load_analysis_pedigree(args)
            args.out.mkdir(exist_ok=True, parents=True)
            target = args.out / "pedigree.txt"
            if target.exists():
                raise FileExistsError("Choose a directory without an existing pedigree.txt")
            _table(target, ["FID", "IID", "FATHER_ID", "MOTHER_ID"], ped)
            print(f"Wrote {len(ped)} SNIPar records after {len(excluded)} duplicate/MZ exclusions")
        elif args.input:
            pedigree(args.input / "samples.tsv", args.input / "pairs.tsv", args.out, args.available)
        else:
            parser.error("Supply --king with --agesex, --pedigree or the screened Workbench --input")
    else:
        prepare(args.input, args.out, relationships=args, vcf=args.vcf, allow_dot=args.allow_dot,
                source_lai=args.source_lai, max_error=args.max_error, available=args.available)


if __name__ == "__main__":
    main()
