"""Construct the full observed, common-mask additive IBD kernel from haplotype tracts."""
from array import array
from collections import defaultdict
from itertools import groupby
from pathlib import Path
import os
import sqlite3
import tempfile

import numpy as np
from scipy import sparse

from . import rdr_hbd, rdr_ibd as ibd


def build(genotyped, segments, mask, hbd, out, tmpdir=None):
    ids = sorted(r["id"] for r in ibd.records(genotyped, ["id"]))
    lookup = {who: j for j, who in enumerate(ids)}
    if not ids or len(ids) != len(lookup) or any(k in ibd.MISSING for k in ids):
        raise ValueError("Require distinct nonmissing genotyped IDs")
    masks, length, _ = ibd.mask_and_origins(mask, None)
    f = rdr_hbd.load_hbd(hbd, lookup, masks, length)[1]
    rows, cols, rel = array("i"), array("i"), array("d")
    with tempfile.TemporaryDirectory(dir=tmpdir) as scratch:
        with sqlite3.connect(str(Path(scratch) / "tracts.sqlite")) as db:
            ibd.ingest_segments(db, segments, masks, lookup, defaultdict(int))
            grouped = groupby(ibd.merged_segments(db, lookup), key=lambda r: (r[0], r[2]))
            for (left, right), records in grouped:
                value = sum(row[-1] - row[-2] for row in records) / (2 * length)
                if value > 0:
                    rows.append(lookup[left])
                    cols.append(lookup[right])
                    rel.append(value)
    n = len(ids)
    k = sparse.csr_matrix((np.asarray(rel), (np.asarray(rows), np.asarray(cols))), shape=(n, n))
    k = k + k.T + sparse.diags([1 + f.get(i, 0.0) for i in range(n)])
    # Publish one archive so the ID map and CSR cannot become mismatched.
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=out.parent, suffix=".npz", delete=False) as handle:
        tmp = handle.name
    try:
        np.savez_compressed(
            tmp,
            ids=np.array(ids),
            data=k.data,
            indices=k.indices,
            indptr=k.indptr,
            shape=k.shape,
            mask_cm=length,
            mask_signature=rdr_hbd.mask_signature(masks),
        )
        os.link(tmp, out)
    finally:
        os.unlink(tmp)


def load(path, ids_file=None):
    if ids_file:
        k = sparse.load_npz(path).tocsr()
        ids = np.load(ids_file, allow_pickle=False).astype(str)
    else:
        with np.load(path, allow_pickle=False) as z:
            k = sparse.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
            ids = z["ids"].astype(str)
    if ids.ndim != 1 or len(set(ids)) != len(ids) or k.shape != (len(ids), len(ids)):
        raise ValueError("GRM and ID roster disagree")
    d = k.diagonal()
    if (
        not np.isfinite(k.data).all()
        or k.data.min(initial=0) < -1e-10
        or d.min(initial=2) < 1 - 1e-7
        or d.max(initial=1) > 2 + 1e-7
    ):
        raise ValueError("Expected additive IBD with diagonals 1 + autozygosity")
    if np.max(np.abs((k - k.T).data), initial=0) > 1e-8:
        raise ValueError("Asymmetric diploid IBD")
    return k, ids
