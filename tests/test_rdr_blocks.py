"""Packed designs are self-contained and must give identical results."""
import hashlib
import json
import sqlite3

import numpy as np
import pytest

from snipar import rdr, rdr_blocks as blocks
from snipar.scripts.rdr import main
from test_rdr_pooled_stream import design_at, fit, same_fit


@pytest.mark.parametrize("source", ["direct", "cached", "legacy"])
def test_packed_design(source, tmp_path, monkeypatch):
    a = design_at(tmp_path)
    original = a.out
    reference = fit(a, tmp_path, False, True, "qr", True, anchor=True, native=True)
    data = rdr.load_design(original, memory=True).cross
    monkeypatch.setattr(blocks, "BATCH", 3)
    a.out = tmp_path / "packed.sql"
    if source == "direct":
        a.pack_pairs = True
        rdr.build_design(a)
    else:
        if source == "legacy":
            with sqlite3.connect(original) as con:
                m = json.loads(con.execute("SELECT json FROM metadata").fetchone()[0])
                del m["cross_order"]
                con.execute("UPDATE metadata SET json=?", (json.dumps(m),))
                con.execute("UPDATE cross_pairs SET i=j, j=i WHERE rowid%2=0")
                con.execute("CREATE TABLE old AS SELECT * FROM cross_pairs ORDER BY j,i")
                con.execute("DROP TABLE cross_pairs")
                con.execute("ALTER TABLE old RENAME TO cross_pairs")
        before = hashlib.sha256(original.read_bytes()).digest()
        main(["pack", "--design", str(original), "--out", str(a.out)])
        assert before == hashlib.sha256(original.read_bytes()).digest()
    with pytest.raises(FileExistsError):
        blocks.pack(original, a.out)
    original.unlink()
    packed = rdr.load_design(a.out, memory=True)
    assert blocks.is_packed(packed.metadata)
    for x, y in zip(data, packed.cross):
        if source != "legacy":
            np.testing.assert_array_equal(x, y)
    assert np.all(np.diff(packed.cross[-1]) >= 0)
    np.testing.assert_array_equal(np.sort(packed.cross[-1]), np.sort(data[-1]))
    same_fit(fit(a, tmp_path, False, True, "qr", True), reference)
    same_fit(fit(a, tmp_path, True, False, "qr", True), reference)
    score = fit(a, tmp_path, True, True, "qr", True, anchor=True, native=True, action=True)
    same_fit(score, reference)
    op = score[1]["fixed_anchor"]
    arr = reference[1]["fixed_anchor"]
    v = np.random.default_rng(197).normal(size=(len(arr), 11))
    rows, cols = np.triu_indices(len(arr))
    y, s, _, _ = op.products(v, rows, cols, 0.2)
    np.testing.assert_allclose(y, arr @ v, atol=1.0e-9)
    np.testing.assert_allclose(s, arr[rows, cols], atol=1.0e-9)
    np.testing.assert_allclose(op.matmat(v), arr @ v, atol=1.0e-9)


def test_no_pairs_or_corrupt(tmp_path):
    with sqlite3.connect(":memory:") as db:
        fields = "select 0,1,1,-1.e-12,0."
        assert blocks.save(db, db.execute(fields + " where 0"), 2) == 0
        assert not list(blocks.blocks(db, dict(people=2, cross_pairs=0)))
        db.execute("drop table pair_blocks")
        assert blocks.save(db, db.execute(fields), 2) == 1
        meta = dict(people=2, cross_pairs=1)
        assert next(blocks.blocks(db, meta))[3][0] == -1.0e-12
        db.execute("update pair_blocks set crc=crc+1")
        with pytest.raises(ValueError, match="corrupt"):
            list(blocks.blocks(db, meta))
        db.execute("delete from pair_blocks")
        with pytest.raises(ValueError, match="number of pairs"):
            list(blocks.blocks(db, meta))


def test_no_overwrite(tmp_path):
    a = design_at(tmp_path)
    out = tmp_path / "compact"
    blocks.pack(a.out, out)
    with pytest.raises(ValueError, match="unpacked"):
        blocks.pack(out, tmp_path / "second")
    assert not (tmp_path / "second").exists()
    with pytest.raises(sqlite3.OperationalError):
        blocks.pack(tmp_path / "missing", tmp_path / "third")
    assert not (tmp_path / "missing").exists()
    assert not (tmp_path / "third").exists()
