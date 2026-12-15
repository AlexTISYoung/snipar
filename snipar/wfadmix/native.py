"""Shared SNIPar inputs for pedigree phasing, ancestry and PC analyses."""
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from snipar.genotype_cli import add_analysis_pedigree_options, load_analysis_pedigree, read_id_list

from .estimate import pedigree

_MISSING = {"", "0", ".", "NA", "N/A"}


def add_relationships(parser, legacy=False):
    add_analysis_pedigree_options(parser)
    parser.set_defaults(imp=None)
    parser.add_argument("--keep", help="File with one proband IID per line. Retain their typed parents.")
    parser.add_argument("--pedigree_nan", default="0", help="Additional missing-parent code in --pedigree")
    if legacy:
        parser.add_argument("--families", type=Path, help="Internal Workbench roster, including unresolved roles")


def relationship_rows(args, vcf):
    """Normalize full siblings by parent pair, preserving only actually typed parents.

    Selection never consults phenotypes. Parent IDs outside the VCF still identify
    full siblings. Unknown IDs do not. Repeated use of a person across nuclear
    families is rejected by the existing analysis check.
    """
    if getattr(args, "families", None) is not None:
        if args.pedigree or args.king or args.agesex or args.keep or args.pedigree_nan != "0":
            raise ValueError("Choose --pedigree or --king with --agesex, or an internal --families roster")
        return args.families
    from snipar.pedigree import get_sibpairs_from_ped
    from snipar.vcf import _sample_header, _vcf_lines

    ped, excluded = load_analysis_pedigree(args)
    with _vcf_lines(Path(vcf)) as f:
        header, _ = _sample_header(f, vcf)
    typed = {s.decode() for s in header} - excluded
    if args.king and any(x in typed for fid in set(ped[:, 0]) for x in (fid+"___P", fid+"___M")):
        raise ValueError("VCF IDs collide with KING placeholder IDs. Supply an explicit pedigree.")
    if args.pedigree_nan != "0":
        if args.king:
            raise ValueError("--pedigree_nan only applies to --pedigree")
        parents = ped[:, 2:4]
        parents[parents == args.pedigree_nan] = "0"
    if len(set(ped[:, 1])) != len(ped):
        raise ValueError("Duplicate IID in pedigree")
    if typed.intersection(_MISSING | {args.pedigree_nan}):
        raise ValueError("VCF sample ID collides with a missing-parent code")
    selected = typed if args.keep is None else typed.intersection(read_id_list(args.keep))
    # Exclude unavailable probands, never their genotyped parents, before grouping.
    ped = ped[[iid in selected for iid in ped[:, 1]]]
    original = {iid: fid for fid, iid in ped[:, :2]}
    _, grouped = get_sibpairs_from_ped(ped, return_pairs=False, retain_incomplete=True)
    groups = defaultdict(list)
    for group, iid, father, mother in grouped:
        known = [p for p in (father, mother) if p not in _MISSING]
        if iid in known or len(set(known)) != len(known):
            raise ValueError("Self-parent or repeated parent in pedigree")
        parents = [(p, r) for p, r in ((father, "father"), (mother, "mother")) if p in typed]
        groups[group].append((iid, parents))
    retained = [block for block in groups.values() if len(block) >= 2 or block[0][1]]
    # Keep original labels where unambiguous. Distinct full-sib groups may share a FID.
    labels = [min(original[i] for i, _ in block) for block in retained]
    counts = Counter(labels)
    rows = []
    seen_fids = set()
    for label, block in zip(labels, retained):
        fid = label if counts[label] == 1 else label + "__" + min(i for i, _ in block)
        if fid in seen_fids:
            raise ValueError("Ambiguous generated family label. Supply distinct FIDs.")
        seen_fids.add(fid)
        for child, parents in block:
            (p, a), (q, b) = (parents + [("", ""), ("", "")])[:2]
            rows.append(dict(family=str(fid), child=str(child), parent1=str(p), parent2=str(q),
                             role1=a, role2=b, y=""))
    if not rows:
        raise ValueError("No typed parent–offspring pairs or full siblings in the selected VCF samples")
    rows.sort(key=lambda r: (r["family"], r["child"]))
    pedigree(rows)
    print(f"Using {len(rows)} offspring in {len(retained)} disjoint nuclear families")
    return rows


def add_outcomes(parser):
    parser.add_argument("--phenofile", help="SNIPar phenotype table. Match by IID, overriding embedded values.")
    field = parser.add_mutually_exclusive_group()
    field.add_argument("--pheno", "--phen", dest="phen", help="Phenotype column name")
    field.add_argument("--phen_index", type=int, help="One-based phenotype index (default first)")
    parser.add_argument("--missing_char", default="NA")
    parser.add_argument("--covar", help="SNIPar covariates, with FID IID followed by numeric columns")
    parser.add_argument("--scale_phen", action="store_true", help="Divide phenotype by its SD, leaving exposure units intact")


def analysis_inputs(args, scores):
    """Join external outcomes only at fit time. Keep scored files reusable across traits."""
    from .estimate import score_rows
    embedded = getattr(args, "covariates", [])
    if (args.phen is not None or args.phen_index is not None) and not args.phenofile:
        raise ValueError("--phen and --phen_index require --phenofile")
    if args.covar and embedded:
        raise ValueError("Use --covar or embedded --covariates")
    if not (args.phenofile or args.covar or args.scale_phen):
        rows = score_rows(scores)
        if rows and all(r.get("y") in ("", ".", "NA", None) for r in rows):
            raise ValueError("Supply --phenofile for ancestry scores without embedded outcomes")
        return rows, embedded, {}
    from snipar.read.phenotype import read_covariates, read_phenotype

    rows = score_rows(scores)
    if args.phenofile:
        y = read_phenotype(args.phenofile, column=args.phen, column_index=args.phen_index,
                           na_values=args.missing_char)
        values = dict(zip(y.ids, np.asarray(y.gts[:, 0], float)))
        for r in rows:
            r["y"] = values.get(r["child"], "")
    valid = [r for r in rows if r["y"] not in ("", ".", "NA")]
    if not valid:
        raise ValueError("No matching offspring phenotypes. Check --phenofile and IID")
    meta = {"matched_phenotypes": len(valid), "scale_phen": args.scale_phen}
    if args.scale_phen:
        sd = float(np.std([float(r["y"]) for r in valid]))
        if not np.isfinite(sd) or sd <= 0:
            raise ValueError("Cannot standardize a constant or invalid phenotype")
        for r in valid:
            r["y"] = float(r["y"]) / sd
        meta["phenotype_sd"] = sd
    if args.covar:
        x = read_covariates(args.covar, pheno_ids=np.array([r["child"] for r in valid]),
                            missing_char=args.missing_char)
        if len(set(x.ids)) != len(x.ids):
            raise ValueError("Duplicate IID in --covar")
        names = [str(c) for c in x.sid]
        if (len(set(names)) != len(names) or any(
                c in {"family", "child", "parent1", "parent2", "role1", "role2", "y"}
                or c.startswith(("x_", "p1_", "p2_", "t1_", "t2_")) for c in names)):
            raise ValueError("Covariate names must be unique and distinct from family and score fields")
        lookup = dict(zip(x.ids, np.asarray(x.gts)))
        for r in rows:
            r.update(zip(names, lookup.get(r["child"], [""] * len(names))))
        embedded = names
    return rows, embedded, meta


def describe_outcome(result, meta):
    if meta:
        result["phenotype"] = meta
        if meta["scale_phen"]:
            result["units"] = result["units"].replace("outcome per", "outcome SD per")
    return result
