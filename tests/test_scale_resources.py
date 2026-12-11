from types import SimpleNamespace

import pytest

from snipar import resources


def test_batch_memory_bounds_include_fixed_and_concurrent_work(monkeypatch):
    monkeypatch.setattr(resources, 'available_cpus', lambda: 12)
    assert resources.plan_batches(1000, 10, 10, fixed_bytes_per_worker=50,
                                  fixed_bytes=100, memory_limit=601) == (8, 1)
    assert resources.plan_batches(1000, 10, 2, fixed_bytes_per_worker=50,
                                  fixed_bytes=100, memory_limit=1300) == (2, 55)
    assert resources.plan_batches(1000, 10, 2, 11, memory_limit=10000) == (2, 11)
    with pytest.raises(MemoryError, match='minimum workspace'):
        resources.plan_batches(10, 100, 2, memory_limit=99)


def test_container_and_scheduler_limits(tmp_path, monkeypatch):
    group = tmp_path / 'child'
    group.mkdir()
    for path, max_mem, usage, cpus in ((tmp_path, 3000, 2500, '200000 100000'),
                                       (group, 2000, 1000, 'max 100000')):
        (path / 'memory.max').write_text(str(max_mem))
        (path / 'memory.current').write_text(str(usage))
        (path / 'cpu.max').write_text(cpus)
    monkeypatch.setattr(resources, '_cgroup_dirs', lambda: iter((('', group), ('', tmp_path))))
    monkeypatch.setattr(resources.psutil, 'virtual_memory', lambda: SimpleNamespace(available=100_000))
    monkeypatch.setattr(resources.os, 'process_cpu_count', lambda: 16, raising=False)
    assert resources.get_memory_budget() == 300
    assert resources.available_cpus() == 2
    monkeypatch.setenv('SLURM_CPUS_PER_TASK', '1')
    assert resources.available_cpus() == 1


def test_spawn_environment_restored(monkeypatch):
    monkeypatch.setenv('OPENBLAS_NUM_THREADS', '8')
    monkeypatch.delenv('MKL_NUM_THREADS', raising=False)
    with resources.worker_environment(2):
        assert resources.os.environ['OPENBLAS_NUM_THREADS'] == '2'
        assert resources.os.environ['MKL_NUM_THREADS'] == '2'
    assert resources.os.environ['OPENBLAS_NUM_THREADS'] == '8'
    assert 'MKL_NUM_THREADS' not in resources.os.environ


def test_dense_workspaces_share_one_limit_across_threads(monkeypatch):
    from concurrent.futures import ThreadPoolExecutor

    monkeypatch.setattr(resources, "get_memory_budget", lambda: 200)
    def probe():
        with resources.reserve_dense_workspace(81, 100) as acquired:
            return acquired
    with ThreadPoolExecutor(max_workers=1) as pool:
        with resources.reserve_dense_workspace(20, 100) as first:
            assert first and not pool.submit(probe).result()
            with resources.reserve_dense_workspace(80, 100) as second:
                assert second
        assert pool.submit(probe).result()
    with resources.reserve_dense_workspace(201, 300) as beyond_headroom:
        assert not beyond_headroom


@pytest.mark.parametrize("controller", ["", "memory"])
def test_reclaim_only_clean_inactive_file(tmp_path, monkeypatch, controller):
    v1 = bool(controller)
    (tmp_path / ("memory.limit_in_bytes" if v1 else "memory.high")).write_text("1000")
    (tmp_path / ("memory.usage_in_bytes" if v1 else "memory.current")).write_text("990")
    keys = ("total_inactive_file", "total_dirty", "total_writeback") if v1 else (
        "inactive_file", "file_dirty", "file_writeback")
    (tmp_path / "memory.stat").write_text("".join(f"{k} {v}\n" for k, v in zip(keys, [400, 80, 10])))
    monkeypatch.setattr(resources, "_cgroup_dirs", lambda: [(controller, tmp_path)])
    monkeypatch.setattr(resources.psutil, "virtual_memory", lambda: SimpleNamespace(available=10000))
    monkeypatch.delenv("SLURM_MEM_PER_NODE", raising=False)
    monkeypatch.delenv("SLURM_MEM_PER_CPU", raising=False)
    assert resources.get_memory_budget() == (10 + 310) * 3 // 5
