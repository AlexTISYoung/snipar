"""Shared, lossless ID and tabular I/O for SNIPAR commands."""
import csv
import gzip
from itertools import chain

import numpy as np

PEDIGREE_COLUMNS = ("FID", "IID", "FATHER_ID", "MOTHER_ID")
PED_FIELDS = ("family_id", "child_id", "mother_id", "father_id", "block_id")
MISSING = {"", "0", ".", "NA", "N/A", "nan", "-9"}
PED_HELP = (
    "SNIPar FID IID FATHER_ID MOTHER_ID (optional header), or GRDR "
    "family_id child_id mother_id father_id block_id"
)


def table_rows(path):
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
    rows = table_rows(path)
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


def read_relationships(path, columns, *, numeric=(), chunksize=None):
    """Read a KING pair file or a relatedness table without coercing sample IDs."""
    import pandas as pd

    return pd.read_csv(
        path,
        sep=r"\s+",
        usecols=columns,
        keep_default_na=False,
        dtype={k: float if k in numeric else str for k in columns},
        chunksize=chunksize,
    )


def gcta_ids(prefix):
    """Return IIDs in the one-based row order used by the companion GCTA GRM."""
    return np.loadtxt(f"{prefix}.grm.id", dtype=str, usecols=1, ndmin=1)


def records(path, required=(), digest=None):
    """Read a named TSV, optionally hashing its original lines for cache validation."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as handle:

        def signed_lines():
            for line in handle:
                digest.update(line.encode("utf-8"))
                yield line

        reader = csv.DictReader(handle if digest is None else signed_lines(), delimiter="\t")
        header = reader.fieldnames
        # Excel-exported cohort manifests can start with a byte order mark.
        if header:
            header[0] = header[0].removeprefix("\ufeff")
        if not header or len(header) != len(set(header)):
            raise ValueError(f"Missing or repeated column name in {path}")
        if not set(required).issubset(header):
            raise ValueError(f"{path} requires columns {', '.join(required)}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Invalid field count on line {reader.line_num} of {path}")
            yield row


def write_table(path, rows, *, fields=None):
    """Write a named TSV. Nonfinite numeric results have a single missing token."""
    rows = iter(rows)
    if fields is None:
        first = next(rows)
        fields = list(first)
        rows = chain((first,), rows)
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: "NA" if isinstance(v, (float, np.floating)) and not np.isfinite(v) else v
                    for k, v in row.items()
                }
            )


def write_columns(path, columns, data, *, delimiter=" "):
    """Write a rectangular table with an explicit header, keeping IDs as strings."""
    values = np.asarray(data)
    if values.ndim != 2 or values.shape[1] != len(columns):
        raise ValueError("Column count does not match header")
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", newline="") as target:
        writer = csv.writer(target, delimiter=delimiter, lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(values)


def pedigree_records(path):
    """Return (has_explicit_blocks, rows). Positional rows always put father first.

    Preserve the original FIDs and founder rows. Grouping into nuclear families
    is a separate analysis step. A named GRDR table can put the parents in either
    order. An explicit block ID stays attached to its family and child.
    """
    rows = table_rows(path)
    first = next(rows)
    named = set(PED_FIELDS[:4]).issubset(first)
    if set(PEDIGREE_COLUMNS).issubset(first) and tuple(first[:4]) != PEDIGREE_COLUMNS:
        raise ValueError("Expected " + PED_HELP)
    if named or tuple(first[:4]) == PEDIGREE_COLUMNS:
        if len(first) != len(set(first)):
            raise ValueError("Duplicate pedigree columns")
        block = first.index("block_id") if "block_id" in first else None
        ids = ("family_id", "child_id", "father_id", "mother_id")
        fields = ids if named else PEDIGREE_COLUMNS
        indices = [first.index(k) for k in fields]

        def project():
            for row in rows:
                if len(row) != len(first):
                    raise ValueError("Malformed GRDR pedigree row" if named else "Malformed pedigree row")
                if block is not None:
                    yield dict(zip(ids, (row[i] for i in indices)), block_id=row[block])
                else:
                    yield [row[i] for i in indices]

        return block is not None, project()
    if first[:2] == ["FID", "IID"]:
        if (
            len(first) < 4
            or first[2].upper() in ("MOTHER_ID", "MOTHER", "MAT")
            or first[3].upper() in ("FATHER_ID", "FATHER", "PAT")
        ):
            raise ValueError("Expected " + PED_HELP)
    elif set(first) & set(PED_FIELDS):
        raise ValueError("Expected " + PED_HELP)
    else:
        rows = chain([first], rows)

    def positional():
        for row in rows:
            if len(row) < 4:
                raise ValueError("Not enough columns in pedigree file. Expected " + PED_HELP)
            yield row[:4]

    return False, positional()


def read_pedigree(path):
    """Read a pedigree into the standard four-column string array."""
    blocked, rows = pedigree_records(path)
    if blocked:
        fields = ("family_id", "child_id", "father_id", "mother_id")
        rows = ([row[k] for k in fields] for row in rows)
    return np.asarray(list(rows), dtype=str).reshape(-1, 4)


def write_pedigree(path, columns, data):
    # The versioned GRDR v1 bundle uses named mother/father fields and block IDs.
    if tuple(columns) == PED_FIELDS:
        return write_table(path, data, fields=PED_FIELDS)
    if tuple(columns[:4]) != PEDIGREE_COLUMNS:
        raise ValueError("Expected " + PED_HELP)
    write_columns(path, columns, data)


def phenotype_columns(header):
    """Return the identity column and phenotype or covariate names in file order."""
    if len(set(header)) != len(header) or "" in header:
        raise ValueError("Empty or duplicate names in phenotype header")
    if header[:2] in (["FID", "IID"], ["#FID", "IID"]):
        header = header[1:]
    if header[:1] == ["IID"]:
        if "id" in header:
            raise ValueError("Ambiguous IID and id in phenotype header")
        return "IID", header[1:]
    if "id" in header:
        return "id", [name for name in header if name != "id"]
    raise ValueError("Phenotype header must start with IID or FID IID, or include GRDR id")


def phenotype_rows(path):
    """Yield one id-first header and rows for a phenotype, PC or covariate file."""
    rows = table_rows(path)
    header = next(rows)
    name, columns = phenotype_columns(header)
    index = header.index(name)
    yield ["id", *columns]
    for line, row in enumerate(rows, 2):
        if len(row) != len(header):
            raise ValueError(f"Wrong field count on phenotype line {line}")
        if index == 0:
            yield row
        elif name == "IID":
            yield row[1:]
        else:
            yield [row[index], *row[:index], *row[index + 1 :]]


def write_phenotypes(path, columns, data):
    phenotype_columns(list(columns))
    write_columns(path, columns, data)


def phenotype_frame(path):
    """Materialize a named covariate panel using the same rows as a streamed fit."""
    import pandas as pd

    rows = phenotype_rows(path)
    header = next(rows)
    return pd.DataFrame.from_records(rows, columns=header).set_index("id", verify_integrity=True)


def read_pcs(path):
    """Read a covariate panel of PCs with either a native or PLINK header."""
    data = phenotype_frame(path)
    return data.index.to_numpy(dtype="S"), data.to_numpy(dtype=float)
