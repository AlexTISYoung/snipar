"""Hard observed-parent transmissions, encoded in the imputation allele orientation."""
import h5py
import numpy as np


def pack_transmissions(calls):
    """Pack four sites into one byte, least-significant two bits first."""
    n = calls.shape[-1]
    padded = np.pad(calls, [(0, 0)] * (calls.ndim - 1) + [(0, (-n) % 4)],
                    constant_values=2)
    return (
        padded[..., ::4] | (padded[..., 1::4] << 2) |
        (padded[..., 2::4] << 4) | (padded[..., 3::4] << 6))


def flank_transmissions(parent, child, half_window=50, threshold=0.999):
    """Call the inherited child homolog by local haplotype agreement, excluding the tested site."""
    n = len(child)
    sites = np.arange(n)
    left = np.maximum(sites - half_window, 0)
    right = np.minimum(sites + half_window + 1, n)
    n_flank = right - left - 1
    matches = np.zeros((n, 2), bool)
    possible_homolog = np.zeros_like(matches)
    for c in range(2):
        for p in range(2):
            good = np.isin(child[:, c], (0, 1)) & np.isin(parent[:, p], (0, 1))
            same = good & (child[:, c] == parent[:, p])
            # Require complete flanking genotypes for this candidate. Missing
            # information on a competing homolog cannot rule that homolog out.
            good_count = np.r_[0, np.cumsum(good)]
            same_count = np.r_[0, np.cumsum(same)]
            n_good = good_count[right] - good_count[left] - good
            n_same = same_count[right] - same_count[left] - same
            possible = n_same + n_flank - n_good >= threshold * n_flank
            possible_homolog[:, c] |= possible
            matches[:, c] |= (n_flank > 0) & (n_good == n_flank) & possible
    values = np.full(n, 2, dtype=np.uint8)
    for c in range(2):
        keep = matches[:, c] & ~possible_homolog[:, 1 - c] & np.isin(child[:, c], (0, 1))
        values[keep] = child[keep, c]
    return values


def write_transmissions(file, sibships, index, phased, half_window, threshold):
    """Write one row per unique child and observed parent; retain ambiguity explicitly."""
    if phased is None:
        return
    pairs = {}
    for family in sibships.itertuples():
        if family.single_parent:
            parent = family.FATHER_ID if family.has_father else family.MOTHER_ID
            for child in family.IID:
                if parent in index and child in index:
                    pairs[child, parent] = None
    if not pairs:
        return
    group = file.create_group("robust_transmissions")
    group["ids"] = np.asarray([pair[0] for pair in pairs], dtype="S")
    group["parent_ids"] = np.asarray([pair[1] for pair in pairs], dtype="S")
    packed = group.create_dataset("packed", (len(pairs), (phased.shape[1] + 3) // 4),
                                  dtype="u1", compression="lzf")
    for row, (child, parent) in enumerate(pairs):
        calls = flank_transmissions(phased[index[parent]], phased[index[child]], half_window, threshold)
        packed[row] = pack_transmissions(calls)


def read_transmissions(file, ids, parent_ids, columns, flipped):
    if "robust_transmissions" not in file:
        return None
    group = file["robust_transmissions"]
    pairs = list(zip(group["ids"].asstr(encoding="utf-8")[:], group["parent_ids"].asstr(encoding="utf-8")[:]))
    packed = group["packed"]
    if (len(pairs) != len(set(pairs)) or len(pairs) != packed.shape[0] or
            len(group["parent_ids"]) != len(group["ids"]) or
            packed.shape[1] != (file["imputed_par_gts"].shape[1] + 3) // 4):
        raise ValueError("Invalid robust transmission dimensions or duplicate child-parent pair")
    pair_index = {pair: i for i, pair in enumerate(pairs)}
    rows = np.array([pair_index.get(pair, -1) for pair in zip(ids, parent_ids)])
    keep = rows >= 0
    calls = np.full((len(ids), len(columns)), 2, dtype=np.uint8)
    if np.any(keep):
        byte_columns, inverse = np.unique(columns // 4, return_inverse=True)
        # Read the requested marker batch, irrespective of chromosome length.
        block = packed[:, byte_columns]
        decoded = (block[rows[keep]][:, inverse] >> (2 * (columns % 4))) & 3
        decoded[:, flipped] ^= (decoded[:, flipped] < 2)
        calls[keep] = decoded
    return calls


def merge_transmissions(file, chunk_paths):
    """Repack chunk boundaries so arbitrary chunk sizes retain exact site alignment."""
    offset = 0
    for path in chunk_paths:
        with h5py.File(path) as chunk:
            if "robust_transmissions" not in chunk:
                if offset:
                    raise ValueError("Inconsistent robust transmissions across chunks")
                return
            source = chunk["robust_transmissions"]
            n = chunk["imputed_par_gts"].shape[1]
            if offset == 0:
                group = file.create_group("robust_transmissions")
                for key in ("ids", "parent_ids"):
                    chunk.copy(source[key], group, name=key)
                out = group.create_dataset("packed", (len(source["ids"]), (file["imputed_par_gts"].shape[1]+3)//4),
                                           dtype="u1", compression="lzf", fillvalue=170)
            elif any(not np.array_equal(source[key][:], group[key][:]) for key in ("ids", "parent_ids")):
                raise ValueError("Robust transmission IDs differ between chunks")
            places = np.arange(n)
            start, stop = offset // 4, (offset+n+3) // 4
            for row in range(out.shape[0]):
                existing = out[row, start:stop]
                codes = (existing.repeat(4) >> (2 * (np.arange(len(existing)*4) % 4))) & 3
                incoming = source["packed"][row]
                codes[offset % 4:offset % 4+n] = (incoming[places // 4] >> (2*(places % 4))) & 3
                out[row, start:stop] = pack_transmissions(codes.astype(np.uint8))
            offset += n
