"""Computational defaults adapt without switching the statistical target."""
import sqlite3
import pytest

from snipar import rdr_compute as policy


def test_storage_threshold_and_override():
    db = sqlite3.connect(":memory:")
    db.execute("ATTACH DATABASE ':memory:' AS raw")
    db.execute("CREATE TABLE raw.xrel(x INTEGER)")
    db.executemany("INSERT INTO raw.xrel VALUES(?)", [(0,)] * 63)
    assert not policy.pair_storage(db, None, 32)
    assert policy.pair_storage(db, True, 32)
    db.execute("INSERT INTO raw.xrel VALUES(0)")
    assert policy.pair_storage(db, None, 32)
    assert not policy.pair_storage(db, False, 32)
    db.close()


def test_workspace_adapts_to_limits_and_preserves_pins(monkeypatch):
    monkeypatch.setattr(policy.resources, "get_memory_budget", lambda: 128 * 2**20)
    args = dict(joint=True, fitted=True, tile=None, probes=None)
    assert policy.score_workspace(10_000, 6, 2, **args) == (32, 32)
    assert policy.marker_updates(5000, 6, 0.0001, None, None) == (16, True)
    assert policy.marker_updates(5000, 6, 0.0001, 0, False) == (0, False)
    assert policy.marker_updates(50, 1, 0.05, None, None) == (0, False)
    assert policy.correlation_probes(128, None) == 0
    assert policy.correlation_probes(257, None) == 256
    assert policy.correlation_probes(128, 65) == 65
    assert policy.score_workspace(64, 1, 2, **dict(args, tile=6, probes=7)) == (6, 7)
    with pytest.raises(MemoryError, match="largest sibship"):
        policy.score_workspace(100_000, 16, 12, **args)
