"""Construct the full observed, common-mask additive IBD kernel from haplotype tracts."""
from array import array
from collections import defaultdict
from itertools import groupby
from pathlib import Path
import os
import json
import hashlib
import sqlite3
import tempfile

import numpy as np
from scipy import sparse

from snipar import rdr_inputs

from . import rdr_hbd, rdr_ibd as ibd


def sibling_values(design, lookup, mask_signature):
    """Use precisely the sibling values that entered this genotype-only design."""
    with sqlite3.connect(Path(design).resolve().as_uri()+"?mode=ro", uri=True) as db:
        meta = json.loads(db.execute("SELECT json FROM metadata").fetchone()[0])
        if meta.get("sibling_ibd_source") not in ("snipar_phased", "snipar_hbd"):
            raise ValueError("--sibling-design requires a cache built with --sibling-states")
        if meta["mask_signature"] != mask_signature:
            raise ValueError("Sibling design and GRM require the same callable mask")
        if meta.get("genotyped_signature") != ibd.roster_signature(lookup):
            raise ValueError("Sibling design and GRM require the same genotyped roster, including typed parents")
        rows = db.execute("""SELECT l.id,t.id,s.r FROM sib_pairs s
                             JOIN people l ON l.person=s.i JOIN people t ON t.person=s.j""")
        values = {tuple(sorted((a,b))):r for a,b,r in rows}
        if len(values) != meta["sib_pairs"]:
            raise ValueError("Sibling design contains incomplete or duplicate dyads")
    return values, meta


def validate_sibling_source(grm, grm_ids, metadata):
    expected = metadata.get("sibling_ibd_signature")
    observed = None
    if grm_ids is None:
        with np.load(grm,allow_pickle=False) as z:
            if "sibling_ibd_signature" in z:
                observed = str(z["sibling_ibd_signature"].item())
    if observed != expected:
        raise ValueError("GRM and design use different sibling IBD sources; rebuild with --sibling-design")


def build(genotyped, segments, mask, hbd, out, tmpdir=None, sibling_design=None,
          *, offspring_only=None, grm_buffer_mib=256):
    """Write observed IBD in ID order. Parent-only rows are optional for joint12.

    Signatures are always checked against all original inputs. Parents' tracts
    enter the design before any rows are dropped from the offspring GRM.
    """
    if offspring_only is None:
        offspring_only = sibling_design is not None
    if grm_buffer_mib < 0:
        raise ValueError("--grm-buffer-mib must be nonnegative")
    if offspring_only and sibling_design is None:
        raise ValueError("--offspring-only needs --sibling-design")
    out = Path(out)
    if out.exists():
        raise FileExistsError(str(out))
    ids = sorted(rdr_inputs.participant_ids(genotyped))
    lookup = {who: j for j, who in enumerate(ids)}
    if not ids or len(ids) != len(lookup) or any(k in ibd.MISSING for k in ids):
        raise ValueError("Require distinct nonmissing genotyped IDs")
    masks, length, _ = ibd.mask_and_origins(mask, None)
    mask_signature = rdr_hbd.mask_signature(masks)
    overrides, meta = sibling_values(sibling_design, lookup, mask_signature) if sibling_design else ({}, {})
    if offspring_only:
        with sqlite3.connect(Path(sibling_design).resolve().as_uri()+"?mode=ro", uri=True) as db:
            eligible = {row[0] for row in db.execute("SELECT id FROM people")}
        if not eligible or not eligible.issubset(lookup):
            raise ValueError("Sibling design has an invalid offspring roster")
        ids = sorted(eligible)
        lookup = {who: j for j, who in enumerate(ids)}
    hbd_digest = hashlib.sha256() if sibling_design else None
    segment_digest = hashlib.sha256() if sibling_design else None
    native = meta.get("sibling_ibd_source")=="snipar_hbd"
    if not hbd and not native:
        raise ValueError("--hbd is required unless the sibling design supplies all HBD estimates")
    f = rdr_hbd.load_hbd(hbd, lookup, masks, length, digest=hbd_digest)[1]
    if sibling_design and hbd_digest.hexdigest() != meta["hbd_signature"]:
        raise ValueError("GRM and sibling design require the same HBD tracts")
    if native:
        with sqlite3.connect(Path(sibling_design).resolve().as_uri()+"?mode=ro", uri=True) as db:
            for who,value in db.execute("SELECT p.id,s.f FROM people p JOIN self_relatedness s USING(person)"):
                f[lookup[who]] = value
        if not hbd and len(f)!=len(lookup):
            raise ValueError("Missing HBD estimates in the sibling design")
    n = len(ids)
    diagonal = np.array([1 + f.get(i, 0.0) for i in range(n)])
    metadata = dict(ids=np.array(ids), mask_cm=length, mask_signature=mask_signature,
                    roster="offspring" if offspring_only else "genotyped")
    if sibling_design:
        for key in ("sibling_ibd_source", "sibling_ibd_signature"):
            metadata[key] = meta[key]
    with tempfile.TemporaryDirectory(dir=tmpdir) as scratch:
        if grm_buffer_mib:
            from .rdr_grm_stream import RowSpool
            spool = RowSpool(scratch, n, grm_buffer_mib)
            emit = spool.append
        else:
            rows, cols, rel = array("i"), array("i"), array("d")

            def emit(i, j, value):
                rows.append(i)
                cols.append(j)
                rel.append(value)

        for (a, b), value in overrides.items():
            if value:
                emit(lookup[a], lookup[b], value)
        scratch_db = Path(scratch) / "tracts.sqlite"
        db = sqlite3.connect(str(scratch_db))
        try:
            ibd.ingest_segments(db, segments, masks, lookup, defaultdict(int), digest=segment_digest)
            if sibling_design and segment_digest.hexdigest() != meta["segments_signature"]:
                raise ValueError("GRM and sibling design require the same haplotype IBD tracts")
            grouped = groupby(ibd.merged_segments(db, lookup), key=lambda r: (r[0], r[2]))
            for (left, right), records in grouped:
                if (left, right) in overrides:
                    continue
                value = sum(row[-1] - row[-2] for row in records) / (2 * length)
                if value > 0:
                    emit(lookup[left], lookup[right], value)
        finally:
            db.close()
        scratch_db.unlink()
        # Keep the ID map and matrix together. Never publish a partial archive.
        out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=out.parent, suffix=".npz", delete=False) as handle:
            tmp = handle.name
        try:
            if grm_buffer_mib:
                spool.save(tmp, diagonal, metadata)
            else:
                k = sparse.csr_matrix((np.asarray(rel), (np.asarray(rows), np.asarray(cols))),
                                      shape=(n, n))
                k = k + k.T + sparse.diags(diagonal)
                k.sort_indices()
                np.savez_compressed(tmp, data=k.data, indices=k.indices, indptr=k.indptr,
                                    shape=k.shape, **metadata)
            os.link(tmp, out)
        finally:
            os.unlink(tmp)


def load(path, ids_file=None, *, require_parents=False):
    if ids_file:
        k = sparse.load_npz(path).tocsr()
        ids = np.load(ids_file, allow_pickle=False).astype(str)
    else:
        with np.load(path, allow_pickle=False) as z:
            if require_parents and "roster" in z and str(z["roster"].item()) == "offspring":
                raise ValueError("This offspring-only GRM cannot establish which parents are typed. "
                                 "Rebuild it with reml-grm --all-genotyped before reml or reml-prepare.")
            k = sparse.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
            ids = z["ids"].astype(str)
    if ids.ndim != 1 or len(set(ids)) != len(ids) or k.shape != (len(ids), len(ids)):
        raise ValueError("GRM and ID roster disagree")
    if k.nnz > 1_000_000:
        # Avoid a transpose and an additional cohort-sized subtraction.
        from .rdr_grm_stream import symmetric
        k.check_format(full_check=True)
        k.sum_duplicates()
        matched = symmetric(k.indptr, k.indices, k.data, 1e-8)
    else:
        matched = np.max(np.abs((k - k.T).data), initial=0) <= 1e-8
    d = k.diagonal()
    if (
        not all(np.isfinite(k.data[j:j+2**20]).all() for j in range(0, k.nnz, 2**20))
        or k.data.min(initial=0) < -1e-10
        or d.min(initial=2) < 1 - 1e-7
        or d.max(initial=1) > 2 + 1e-7
    ):
        raise ValueError("Expected additive IBD with diagonals 1 + autozygosity")
    if not matched:
        raise ValueError("Asymmetric diploid IBD")
    return k, ids
