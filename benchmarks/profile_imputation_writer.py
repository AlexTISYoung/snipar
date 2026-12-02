"""Time one chromosome of family.py --impute, including its HDF5 output stages.

Usage: python benchmarks/profile_imputation_writer.py metrics.json -- <family.py arguments>
Run each format in a fresh process with the same frozen IBD inputs.
"""
import json
import logging
from contextlib import ExitStack
from functools import wraps
from pathlib import Path
import resource
import sys
from time import perf_counter
from unittest.mock import patch


def main():
    # Include package import time in the overall wall clock.
    entered = perf_counter()
    if len(sys.argv) < 4 or sys.argv[2] != '--':
        raise SystemExit(__doc__)
    result_path = Path(sys.argv[1])
    import h5py
    from snipar.scripts import family, impute

    args = family.parser.parse_args(sys.argv[3:])
    if not args.impute or not args.ibd_input or (args.processes or 1) != 1:
        raise ValueError('Supply --impute, precomputed --ibd-input, and one chromosome process')
    seconds = dict(blocks=0., variant_index=0., close=0.)
    n_blocks = 0
    outputs = set()

    def timed(function, stage):
        @wraps(function)
        def record(*a, **kwargs):
            nonlocal n_blocks
            start = perf_counter()
            value = function(*a, **kwargs)
            seconds[stage] += perf_counter() - start
            if stage == 'blocks':
                n_blocks += 1
                outputs.add(a[0].filename)
            return value
        return record

    normal_close = h5py.File.close

    def close(handle):
        if handle and handle.filename in outputs:
            return timed(normal_close, 'close')(handle)
        return normal_close(handle)

    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
    with ExitStack() as stack:
        for function, stage in [('_write_block', 'blocks'), ('write_variant_index', 'variant_index')]:
            stack.enter_context(patch.object(impute, function, timed(getattr(impute, function), stage)))
        stack.enter_context(patch.object(h5py.File, 'close', close))
        family.main(args)
    wall = perf_counter() - entered
    if len(outputs) != 1 or not n_blocks:
        raise RuntimeError('Benchmark requires exactly one imputed chromosome')
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result = dict(encoding=args.imputation_encoding, compression=args.output_compression, blocks=n_blocks,
                  family_seconds=wall, writer_seconds=sum(seconds.values()), writer_stages_seconds=seconds,
                  peak_rss_mib=peak / (1024**2 if sys.platform == 'darwin' else 1024))
    result_path.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
