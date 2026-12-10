import numpy as np
from scipy import sparse
from snipar.rdr_power.quadratic import Quadratic, gram_terms as original

from snipar.rdr_power.projected_gram import gram_terms


def test_projected_trace_bank():
    rng = np.random.default_rng(4182)
    n = 91
    family = rng.integers(0, 53, size=n)
    x = rng.normal(size=(n, 5))
    scores = []
    for rank in (0, 0, 2, 5):
        a = sparse.random(n, n, density=.3, random_state=rng, data_rvs=rng.standard_normal)
        a = (a + a.T).tocsr()
        if rank:
            u, h = rng.normal(size=(n, rank)), rng.normal(size=(rank, rank))
            scores.append(Quadratic(a, u, h + h.T))
        else:
            scores.append(Quadratic(a))
    for design in (None, x, np.column_stack((x, x[:, 1])), np.empty((n, 0))):
        actual = gram_terms(scores, family, design)
        np.testing.assert_allclose(actual, original(scores, family, design), atol=4e-8, rtol=2e-12)
