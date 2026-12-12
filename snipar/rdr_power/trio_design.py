"""Select an exact factorization for complete trios in a joint fit.

Two sets of trios are disconnected only if *all three* covariance
directions have zero entries between them. Fixed effects remain global.
"""
from dataclasses import dataclass

import numpy as np
from scipy import sparse

from .. import resources
from .bank import embedded_kernel
from .converged import BlockREML, fit_trios
from .trio import quadratic_system


def _pattern(matrices):
    """Union of nonzero positions without cancellation of signed entries."""
    adjacency = None
    for a in matrices:
        b = a.astype(bool)
        b.eliminate_zeros()
        adjacency = b if adjacency is None else adjacency.maximum(b)
    _, label = sparse.csgraph.connected_components(adjacency, directed=False)
    return label


def _blocks(label, rows, matrices):
    """Gather local squares in batches by size without a dense global array."""
    counts = np.bincount(label)
    order = np.argsort(label, kind="stable")
    start = np.cumsum(counts) - counts
    result = []
    for size in np.unique(counts):
        index = order[start[counts == size, None] + np.arange(size)]
        v = np.empty((4, len(index), size, size))
        for j, a in enumerate(matrices):
            # Sparse advanced indexing would construct two square index
            # arrays. Instead map nonzeros directly to their block coordinates.
            z = a[index.ravel()].tocoo()
            local = np.empty(len(rows), dtype=np.intp)
            local[index] = np.arange(size)
            v[j].fill(0)
            v[j, z.row // size, z.row % size, local[z.col]] = z.data
        v[3] = np.eye(size)
        result.append((rows[index], v))
    return result


@dataclass
class TrioDesign:
    groups: list | None
    matrices: list | None
    names: np.ndarray
    diagnostics: dict

    @classmethod
    def prepare(cls, trios, select, ids, *, solver="auto", converged=False):
        if solver not in ("auto", "dense", "reference"):
            raise ValueError("Expected auto, dense or reference complete-trio solver")
        names = trios["ids"][select]
        m = len(names)
        source = [trios[key] for key in ("R", "B", "C")]
        split = False
        headroom = resources.get_memory_budget()
        # The full pilot system forms curvature products and the projected
        # precision in addition to K/R, B and C. Check before densifying.
        factor = 24 if converged else 14
        entries = m * m
        diagnostics = dict(requested=solver, measured_trios=m)
        if solver == "auto" and all(sparse.issparse(a) for a in source):
            selected = [a[select][:, select].astype(float, copy=False).tocsr() for a in source]
            for a in selected:
                a.sum_duplicates()
            label = _pattern(selected)
            sizes = np.bincount(label)
            squares = int(sizes @ sizes)
            diagnostics.update(blocks=len(sizes), largest_block=int(max(sizes)))
            # Allow for block bookkeeping. Always try a useful split if
            # the single dense calculation would exceed the allowance.
            split = len(sizes) > 1 and (4 * squares <= 3 * entries or 8 * factor * entries > headroom)
            if split:
                entries = squares
                factor = 24
            else:
                del selected
        needed = 8 * factor * entries
        diagnostics.update(working_matrix_entries=entries, estimated_workspace_bytes=needed)
        if needed > headroom:
            raise MemoryError(
                f"Complete-trio covariance for {m:,} measured trios needs about "
                f"{needed / 2**30:.2f} GiB of additional workspace, "
                f"with {headroom / 2**30:.2f} GiB available. Increase the job allocation. "
                "The sibling contrast solver cannot reduce this cost."
            )
        if split:
            locate = {sample: j for j, sample in enumerate(ids)}
            rows = np.array([locate[name] for name in names])
            groups = _blocks(label, rows, selected)
            diagnostics["used"] = "disconnected_blocks"
            return cls(groups, None, names, diagnostics)
        matrices = []
        for a in source:
            if sparse.issparse(a):
                matrices.append(a[select][:, select].astype(float, copy=False).toarray())
            else:
                matrices.append(np.asarray(a[np.ix_(select, select)], dtype=float))
        diagnostics["used"] = "reference" if solver == "reference" else "dense"
        return cls(None, matrices, names, diagnostics)

    def pilot(self, ids, theta):
        """Use the same common intercept as the original dense Fisher step."""
        if self.groups is None:
            a, _, _ = quadratic_system(
                [*self.matrices, np.eye(len(self.names))], theta, direct_kernel=True
            )
            return embedded_kernel(self.names, ids, a)
        model = BlockREML(self.groups, np.ones((len(ids), 1)), None)
        return model.score_kernel(theta)

    def fit(self, ids, x, y, pilot, *, return_kernel=False):
        if self.groups is None:
            return fit_trios(ids, self.names, self.matrices, x, y, pilot,
                             return_kernel=return_kernel, dense=self.diagnostics["used"] == "dense")
        return BlockREML(self.groups, x, y).fit(
            pilot, ("a", "b", "c", "e"), return_kernel=return_kernel
        )
