"""Lossless, family-ordered pair blocks for repeated GRDR fits.

A packed design is a separate, self-contained SQLite database. Each record
contains five little-endian columns in the order Q, R, i, j, channel. The
two scores keep all double-precision bits. A block key is implied by the
two roster indices. Read-only consumers can check each batch before using
it, without allocating a Python tuple per pair.
"""
from contextlib import closing
from pathlib import Path
import json
import os
import re
import sqlite3
import tempfile
import zlib

import numpy as np

SCHEMA = 2
BATCH = 32768
ORDER = "block_family_pair"


def is_packed(metadata):
    return metadata.get("schema") == SCHEMA


def blocks(db, metadata):
    """Return read-only arrays. Check all offsets before compiled kernels."""
    n = metadata["people"]
    count = 0
    sql = "SELECT n, payload, crc FROM pair_blocks ORDER BY rowid"
    for m, data, crc in db.execute(sql):
        if not (0 < m <= 65536 and len(data) == 25 * m and zlib.crc32(data) == crc):
            raise ValueError("Invalid or corrupt GRDR pair block")
        q, r = np.frombuffer(data, "<f8", 2 * m).reshape(2, m)
        i, j = np.frombuffer(data, "<i4", 2 * m, 16 * m).reshape(2, m)
        c = np.frombuffer(data, "u1", m, 24 * m)
        if i.min() < 0 or j.min() < 0 or i.max() >= n or j.max() >= n or c.min() < 1 or c.max() > 6:
            raise ValueError("Invalid index in packed GRDR pairs")
        count += m
        yield i, j, c, q, r
    if count != metadata["cross_pairs"]:
        raise ValueError("Incorrect number of pairs in packed GRDR design")


def save(db, cursor, n, families=None):
    """Convert ordered (i, j, channel, q, r) rows on the fly."""
    if n > np.iinfo(np.int32).max:
        raise ValueError("Packed pairs require 32-bit roster indices")
    db.execute("CREATE TABLE pair_blocks(n INTEGER, payload BLOB, crc INTEGER)")
    count = 0
    while rows := cursor.fetchmany(BATCH):
        a = np.asarray(rows, dtype=float)
        i, j, c, q, r = a[:, :5].T
        if (
            not np.all(np.isfinite(a))
            or np.any(a[:, :3] != np.floor(a[:, :3]))
            or i.min() < 0
            or j.min() < 0
            or i.max() >= n
            or j.max() >= n
            or c.min() < 1
            or c.max() > 6
        ):
            raise ValueError("Invalid cross-family observation")
        ij = np.asarray((i, j), dtype="<i4")
        if families is not None:
            # Early writers could order children, not families. Keep one
            # orientation throughout each unordered family pair.
            flip = families[ij[0]] > families[ij[1]]
            ij[:, flip] = ij[::-1, flip]
        data = np.asarray((q, r), dtype="<f8").tobytes() + ij.tobytes() + c.astype("u1").tobytes()
        db.execute("INSERT INTO pair_blocks VALUES (?,?,?)", (len(rows), data, zlib.crc32(data)))
        count += len(rows)
    return count


def _convert(db, meta):
    # Copy only data from other tables. Avoid importing executable schema,
    # triggers, or views from a supplied database.
    names = [n for n, in db.execute("SELECT name FROM original.sqlite_master WHERE type='table'")]
    for name in names:
        if name.startswith("sqlite_") or name in {"cross_pairs", "metadata"}:
            continue
        if not re.fullmatch("[a-zA-Z_][a-zA-Z0-9_]*", name):
            raise ValueError("Unexpected table name in GRDR design")
        db.execute(f'CREATE TABLE "{name}" AS SELECT * FROM original."{name}"')
    db.execute("CREATE UNIQUE INDEX roster_person ON people(person)")
    db.execute("CREATE UNIQUE INDEX roster_id ON people(id)")
    roster = db.execute("SELECT person,block_num,family FROM people ORDER BY person").fetchall()
    n = len(roster)
    if n != meta["people"] or any(k != row[0] for k, row in enumerate(roster)):
        raise ValueError("Incomplete or out-of-order GRDR roster")
    families = None
    if meta.get("cross_order") == ORDER:
        cursor = db.execute("SELECT i,j,channel,q,r FROM original.cross_pairs ORDER BY rowid")
    else:
        families = np.unique([x[2] for x in roster], return_inverse=True)[1]
        # The order by pedigree is needed by the pair regression. Every
        # nuclear family must be contained within a single pedigree.
        if len(set((b, f) for _, b, f in roster)) != len(set(families)):
            raise ValueError("A nuclear family spans several pedigree blocks")
        db.execute("CREATE TEMP TABLE codes(person INTEGER PRIMARY KEY,b INTEGER,f INTEGER)")
        db.executemany("INSERT INTO codes VALUES(?,?,?)", ((i, b, int(families[i])) for i, b, _ in roster))
        cursor = db.execute(
            """SELECT p.i,p.j,p.channel,p.q,p.r
            FROM original.cross_pairs p JOIN codes a ON p.i=a.person JOIN codes b ON p.j=b.person
            ORDER BY min(a.b,b.b),max(a.b,b.b),min(a.f,b.f),max(a.f,b.f),p.i,p.j"""
        )
    count = save(db, cursor, n, families)
    if count != meta["cross_pairs"]:
        raise ValueError("Pair count disagrees with design metadata")
    meta.update(schema=SCHEMA, cross_order=ORDER)
    db.execute("CREATE TABLE metadata(json TEXT)")
    db.execute("INSERT INTO metadata VALUES (?)", (json.dumps(meta, allow_nan=False),))


def pack(source, out):
    """Publish an independent design. Never alter or replace the original."""
    source, out = Path(source), Path(out)
    if out.exists():
        raise FileExistsError(f"Choose a new packed design path: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".rdr-pack-") as tmp:
        path = Path(tmp) / "design.sqlite"
        with closing(sqlite3.connect(path, uri=True)) as db, db:
            db.execute("PRAGMA temp_store=FILE")
            db.execute("PRAGMA trusted_schema=OFF")
            db.execute("ATTACH DATABASE ? AS original", (source.resolve().as_uri() + "?mode=ro",))
            meta = json.loads(db.execute("SELECT json FROM original.metadata").fetchone()[0])
            if meta.get("schema") != 1:
                raise ValueError("pack requires an ordinary, unpacked GRDR design")
            _convert(db, meta)
        os.link(path, out)
    return meta
