import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples/rdr_aou"))
from wgs_ld_reference import reference


def test_ld_window_and_tile_boundaries():
    class Bed:
        bp_position = np.array([1, 100, 500001, 500002, 1500000])
        chromosome = ["1"] * 5
        sid = np.array(list("abcde"))
        x = np.random.default_rng(32).integers(0, 3, size=(20, 5)).astype(float)
        def read(self, index, dtype, num_threads):
            return self.x[index].astype(dtype)
    bed = Bed()
    r2 = np.corrcoef(bed.x.T)**2
    near = abs(bed.bp_position[:, None] - bed.bp_position) <= 500000
    for tile in (1, 2, 5):
        ids, maf, ld = zip(*reference(bed, tile))
        assert list(ids) == list(bed.sid)
        np.testing.assert_allclose(ld, (r2 * near).sum(axis=1), atol=1e-6)
