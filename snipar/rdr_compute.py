"""Numerical defaults for GRDR. Statistical model selection is separate."""
from . import resources

MIB = 2**20


def pair_storage(connection, requested, batch):
    """Check at most two batches of the existing pair table on disk."""
    if requested is not None:
        return requested
    return connection.execute(
        "SELECT 1 FROM raw.xrel LIMIT 1 OFFSET ?", (2 * batch - 1,)
    ).fetchone() is not None


def marker_updates(n, bins, min_maf, buffer_mib, sparse_updates):
    """Buffer rank updates across input batches and let rare sites use carriers."""
    if buffer_mib is None:
        buffer_mib = 0
        if n >= 1024 or bins > 1:
            # Two float32 rows (K and Q) per site per bin. Leave most
            # of the memory for genotype blocks and the output mappings.
            row = 8 * n * bins
            target = (row * 512 + MIB - 1) // MIB
            buffer_mib = min(512, target, resources.get_memory_budget() // (8 * MIB))
            if buffer_mib * MIB < row:
                buffer_mib = 0
    if sparse_updates is None:
        sparse_updates = n >= 1024 and min_maf < 0.01
    return int(buffer_mib), bool(sparse_updates)


def score_workspace(n, bins, largest, *, joint, tile, probes, fitted, correlation=False):
    """Plan the two concurrent workspaces, in MiB, for marker inference.

    Keep half the observed headroom for fixed arrays and other scratch
    work. A named user budget remains an explicit override. The file
    mappings, genotype cache and any native IBD operation are separate.
    """
    if (tile is not None and (not fitted or probes is not None)) or tile == 0:
        return tile, probes
    available = resources.get_memory_budget() // (2 * MIB)
    row = 8 * n * (3 * bins + 12 + 3 * int(joint))
    minimum = (row * largest + MIB - 1) // MIB
    if tile is None:
        remaining = available - (probes or 0) if fitted else available
        target = remaining // 2 if fitted and probes is None else remaining
        tile = max(minimum, min(512, target))
        if minimum > remaining:
            raise MemoryError(
                f"One tile holding the largest sibship needs {minimum} MiB. "
                "Increase job memory or reduce the other workspace."
            )
    if fitted and probes is None:
        probes = min(512 if correlation else 2048, available - tile)
        if probes < 1:
            raise MemoryError(
                "Insufficient space for trace probes. Reduce --tile-mib or increase job memory."
            )
    return int(tile), probes


def correlation_probes(n, requested):
    """Use the coordinate basis if it costs no more than the default probes."""
    if requested is not None:
        return requested
    return 0 if n <= 256 else 256
