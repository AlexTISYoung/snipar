"""Bounded, ordered dispatch of independent delete-group fits."""
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
import os
import sys

import numpy as np
from scipy import sparse

GIB = 1024**3


def process_peak_bytes():
    # getrusage reports KiB on Linux and bytes on macOS.
    if sys.platform not in ("linux", "darwin"):
        return None
    from resource import RUSAGE_SELF, getrusage
    return getrusage(RUSAGE_SELF).ru_maxrss * (1024 if sys.platform == "linux" else 1)


def worker_count(requested, groups, memory_gib):
    if requested == 1 or groups < 2:
        return 1
    try:
        import psutil
        from threadpoolctl import threadpool_info
        from snipar.resources import available_cpus, get_memory_budget
    except ImportError:
        return 1
    try:
        peak = process_peak_bytes()
        pools = threadpool_info()
        if not peak or not any(p["user_api"] == "blas" for p in pools):
            return 1
        counts = [int(p["num_threads"]) for p in pools]
        if min(counts) < 1:
            return 1
        cpus = available_cpus()
        if hasattr(os, "sched_getaffinity"):
            cpus = min(cpus, len(os.sched_getaffinity(0)))
        budget = get_memory_budget()
        if memory_gib is not None:
            current = psutil.Process().memory_info().rss
            budget = min(budget, int(.8 * (memory_gib*GIB-current)))
        # Charge each worker the full process peak (including the shared design)
        # plus headroom for deletions following a different likelihood path.
        per_worker = max(GIB, (5*peak+3)//4)
        return max(1, min(requested, groups, cpus//max(counts), budget//per_worker))
    except (OSError, ImportError, ValueError, KeyError, AttributeError, TypeError, OverflowError, psutil.Error):
        return 1


def protect_inputs(edges, trios, grm):
    """Prevent writes to the common score arrays and CSR buffers in a refit."""
    for bank in (edges, edges.get("origin_edges", {}), trios or {}):
        for value in bank.values():
            if isinstance(value, np.ndarray):
                value.setflags(write=False)
            elif sparse.issparse(value):
                for array in (value.data, value.indices, value.indptr):
                    array.setflags(write=False)
    if grm is not None:
        kin = grm[0]
        for array in (kin.data, kin.indices, kin.indptr):
            array.setflags(write=False)


def ordered_refits(fit, groups, workers):
    if workers == 1:
        yield from map(fit, groups)
        return
    groups = iter(groups)
    with ThreadPoolExecutor(max_workers=workers) as executor:
        pending = deque(executor.submit(fit, group) for group in islice(groups, workers))
        for group in groups:
            yield pending.popleft().result()
            pending.append(executor.submit(fit, group))
        for future in pending:
            yield future.result()
