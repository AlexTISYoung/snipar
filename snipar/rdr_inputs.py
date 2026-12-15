"""Shared SNIPar and legacy GRDR family and phenotype table readers."""
import csv
import gzip
from collections import defaultdict
from contextlib import contextmanager
from itertools import chain
from pathlib import Path

PED_FIELDS = ("family_id", "child_id", "mother_id", "father_id", "block_id")
MISSING = {"", "0", ".", "NA", "N/A", "nan", "-9"}
PED_HELP = ("SNIPar FID IID FATHER_ID MOTHER_ID (optional header), or GRDR "
            "family_id child_id mother_id father_id block_id")


def _table(path):
    """Preserve empty fields in old TSVs and string IDs including leading zeros."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as handle:
        lines = (s for s in handle if s.strip())
        first = next(lines, "")
        if not first:
            raise ValueError(f"Empty table: {path}")
        lines = chain([first], lines)
        if "\t" in first and first.split("\t")[0] in ("id", "family_id"):
            yield from csv.reader(lines, delimiter="\t")
        elif "\t" in first and not any(" " in x.strip() for x in first.split("\t")):
            for row in csv.reader(lines, delimiter="\t"):
                yield [value.strip() for value in row]
        else:
            for line in lines:
                yield line.split()


def participant_ids(path):
    """Accept a headerless IID list, or a table with id / IID."""
    rows = _table(path)
    first = next(rows)
    if "IID" in first or "id" in first:
        index = first.index("IID" if "IID" in first else "id")
    else:
        if len(first) != 1:
            raise ValueError(f"{path} needs an IID header or one IID per line")
        rows = chain([first], rows)
        index = 0
    for row in rows:
        if len(row) != len(first) or not row[index]:
            raise ValueError(f"Malformed ID list: {path}")
        yield row[index]


def native_families(rows):
    """Use the observed GWAS sibship key, and components of the whole pedigree for deletions."""
    # Keep ID and FID namespaces separate. A single FID may cover several
    # nuclear families. Known parents can link families across different FIDs.
    links = {}

    def root(key):
        links.setdefault(key, key)
        while key != links[key]:
            links[key] = links[links[key]]
            key = links[key]
        return key

    people, parent_rows = {}, set()
    for row in rows:
        if len(row) < 4:
            raise ValueError("Expected " + PED_HELP)
        fid, iid, father, mother = row[:4]
        father, mother = ("0" if p in MISSING else p for p in (father, mother))
        if (not fid or iid in MISSING or iid in people or iid in (father, mother)
                or father == mother != "0"):
            raise ValueError("Missing or duplicate IID, or invalid parent IDs in SNIPar pedigree")
        people[iid] = (fid, father, mother)
        component = root((0, fid))
        for person in (iid, father, mother):
            if person != "0":
                other = root((1, person))
                component, other = sorted((component, other))
                links[other] = component
        parent_rows.update((fid, p) for p in (father, mother) if p != "0")

    # As in read.family.observed_family_rows, founder records in the same
    # FID as their children must not turn two spouses into full siblings.
    groups = defaultdict(set)
    for iid, (fid, father, mother) in people.items():
        if father == mother == "0" and (fid, iid) in parent_rows:
            continue
        groups[fid].add((father, mother))
    # Preserve the original family label in the ordinary one-sibship case.
    # Allocate collision-free labels for split FIDs and reserved names (e.g. KING 0).
    used = set(groups)
    names = {}
    for fid in sorted(groups):
        for index, pair in enumerate(sorted(groups[fid]), 1):
            name = fid
            if fid in MISSING or len(groups[fid]) > 1:
                name = f"{fid}__{index}"
                while name in used:
                    name += "_"
            used.add(name)
            names[(fid, *pair)] = name
    for iid, key in people.items():
        fid, father, mother = key
        if father == mother == "0" and (fid, iid) in parent_rows:
            continue
        yield dict(family_id=names[key], child_id=iid, father_id=father, mother_id=mother,
                   block_id="ped:" + root((0, fid))[1])


def pedigree_rows(path, *, typed=None, ancestry=None):
    """Adapt native pedigrees without reinterpreting explicit GRDR blocks."""
    rows = _table(path)
    first = next(rows)
    if set(PED_FIELDS[:4]).issubset(first) and len(first) != len(set(first)):
        raise ValueError("Duplicate pedigree columns")
    if set(PED_FIELDS).issubset(first):
        for row in rows:
            if len(row) != len(first):
                raise ValueError("Malformed GRDR pedigree row")
            yield dict(zip(first, row))
        return
    if set(PED_FIELDS[:4]).issubset(first):
        # A named GRDR table can omit the block column too.
        fields = [first.index(k) for k in ("family_id", "child_id", "father_id", "mother_id")]

        def reorder(source):
            for row in source:
                if len(row) != len(first):
                    raise ValueError("Malformed GRDR pedigree row")
                yield [row[i] for i in fields]

        rows = reorder(rows)
    elif first[:2] == ["FID", "IID"]:
        if (len(first) < 4 or first[2].upper() in ("MOTHER_ID", "MOTHER", "MAT")
                or first[3].upper() in ("FATHER_ID", "FATHER", "PAT")):
            raise ValueError("Expected " + PED_HELP)
    elif set(first) & set(PED_FIELDS):
        raise ValueError("Expected " + PED_HELP)
    else:
        rows = chain([first], rows)
    for row in native_families(rows):
        if ancestry is not None:
            # Retain descent paths through untyped intermediates for IBD exclusions.
            ancestry[row["child_id"]] = tuple(row[k] for k in ("mother_id", "father_id")
                                               if row[k] not in MISSING)
        if typed is None or row["child_id"] in typed:
            yield row


def _outcomes(path):
    rows = _table(path)
    header = next(rows)
    if len(set(header)) != len(header) or "" in header:
        raise ValueError("Empty or duplicate names in phenotype header")
    if header[:2] == ["FID", "IID"]:
        header = header[1:]
        rows = (row[1:] for row in rows)
    if header[0] == "IID":
        if "id" in header:
            raise ValueError("Ambiguous IID and id in phenotype header")
        header[0] = "id"
    if "id" not in header:
        raise ValueError("Expected IID, FID IID or id in phenotype header")
    yield header
    for line, row in enumerate(rows, 2):
        if len(row) != len(header):
            raise ValueError(f"Wrong field count on phenotype line {line}")
        yield row


def add_sample_options(parser):
    parser.add_argument("--keep", type=Path, help="One measured offspring IID per line. Retains family references.")
    parser.add_argument("--covar", type=Path, help="Separate IID or FID IID covariate file. Default uses all columns.")


def sample_options(args):
    return dict(keep=getattr(args, "keep", None), covar=getattr(args, "covar", None))


def resolve_columns(args):
    """Resolve external covariate names before validating the fit or saving metadata."""
    if getattr(args, "covar", None) is not None:
        available = [k for k in next(_outcomes(args.covar)) if k != "id"]
        if not available or not set(args.covariates) <= set(available):
            raise ValueError("Missing requested covariates in --covar")
        if not args.covariates:
            args.covariates = available
    return args


@contextmanager
def phenotype_table(path, covariates, *, keep=None, covar=None):
    """Join by IID only. Restrict measured people after building the family design."""
    selected = set(participant_ids(keep)) if keep is not None else None
    table = _outcomes(path)
    header = next(table)
    iid = header.index("id")
    values = {}
    if covar is not None:
        columns = _outcomes(covar)
        names = next(columns)
        if set(covariates).intersection(header):
            raise ValueError("Covariate names occur in both phenotype and --covar files")
        ix = names.index("id")
        offsets = [names.index(key) for key in covariates]
        for row in columns:
            if row[ix] in values:
                raise ValueError("Duplicate IID in --covar")
            values[row[ix]] = [row[j] for j in offsets]
        header = [*header, *covariates]

    def joined():
        yield header
        for row in table:
            who = row[iid]
            if selected is not None and who not in selected:
                continue
            if covar is not None:
                row.extend(values.get(who, ["NA"] * len(covariates)))
            yield row

    try:
        yield joined()
    finally:
        table.close()


def outcome_records(path, trait, covariates, **options):
    with phenotype_table(path, covariates, **options) as table:
        names = next(table)
        if not {"id", trait, *covariates}.issubset(names):
            raise ValueError(f"{path} requires columns {', '.join(['id', trait, *covariates])}")
        for row in table:
            yield dict(zip(names, row))
