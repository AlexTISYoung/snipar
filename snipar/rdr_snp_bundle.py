"""The versioned on-disk SNP kernel roster shared by snp-grm, snp-fit and snp-rhe."""
import json
from pathlib import Path

import numpy as np

from . import rdr_inputs
from .tables import MISSING, PED_FIELDS, pedigree_records, records, write_pedigree, write_table

FORMAT = "snipar-snp-grm-v1"


def write_roster(stage, roster):
    files = dict(
        format=FORMAT,
        ids="ids.npy",
        families="families.npy",
        blocks="blocks.npy",
        pedigree="pedigree.tsv",
        excluded_families="excluded_families.tsv",
    )
    for key, values in (("ids", roster.ids), ("families", roster.family), ("blocks", roster.block)):
        np.save(stage / files[key], values, allow_pickle=False)
    write_pedigree(stage / files["pedigree"], PED_FIELDS, roster.rows)
    write_table(
        stage / files["excluded_families"],
        (dict(family1=a, family2=b) for a, b in roster.exclusions),
        fields=("family1", "family2"),
    )
    return files


def load_bundle(directory):
    root = Path(directory)
    manifest = json.loads((root / "manifest.json").read_text())
    if manifest.get("format") != FORMAT:
        raise ValueError("Expected snipar-snp-grm-v1 matrix bundle")

    def load(field):
        return np.load(root / field, mmap_mode="r", allow_pickle=False)

    ids, family, block = (load(manifest[key]) for key in ("ids", "families", "blocks"))
    if (
        ids.ndim != 1
        or ids.size == 0
        or family.shape != ids.shape
        or block.shape != ids.shape
        or any(a.dtype.kind != "U" for a in (ids, family, block))
    ):
        raise ValueError("Expected nonempty aligned Unicode ID, family and block vectors")
    if len(set(ids)) != len(ids) or any(set(a) & MISSING for a in (ids, family, block)):
        raise ValueError("Missing ID, family or pedigree block, or duplicate participant ID")
    blocks = {}
    for f, b in zip(family, block):
        if blocks.setdefault(f, b) != b:
            raise ValueError("Nuclear family split across pedigree blocks")
    bins = []
    for item in manifest["bins"]:
        name = item["name"]
        if not isinstance(name, str) or not name.strip() or int(item["markers"]) <= 0:
            raise ValueError("Each requested SNP bin needs a name and passing markers")
        k, q = load(item["K"]), load(item["Q"])
        if k.shape != (len(ids), len(ids)) or k.shape != q.shape:
            raise ValueError(f"Kernel dimensions for {name} do not match the bundle roster")
        bins.append((name, k, q))
    if not bins or len({b[0] for b in bins}) != len(bins):
        raise ValueError("Expected at least one uniquely named SNP bin")
    return manifest, ids, family, block, bins


def validated_exclusions(root, manifest, ids, families, blocks, pedigree=None):
    """Verify matrix pedigree labels and read the excluded nuclear family pairs."""
    ped = root / manifest["pedigree"]
    cols = PED_FIELDS
    blocked, pedigree_data = pedigree_records(ped)
    if not blocked:
        raise ValueError("Matrix pedigree requires block_id")
    rows = {}
    for row in pedigree_data:
        child = row["child_id"]
        if child in rows:
            raise ValueError("Duplicate IID in matrix pedigree")
        rows[child] = (row["family_id"], row["block_id"])
    if any(rows.get(i) != (f, b) for i, f, b in zip(ids, families, blocks)):
        raise ValueError("Matrix labels do not match the pedigree in the bundle")
    if pedigree is not None:
        # Parentage controls how Q was constructed; an edited pedigree requires rebuilding Q.
        def pedigree_rows(path):
            return sorted(tuple(r[k] for k in cols) for r in rdr_inputs.pedigree_rows(path))

        if pedigree_rows(pedigree) != pedigree_rows(ped):
            raise ValueError("--pedigree differs from the one used to construct the SNP matrices")
    exclusions = [
        (r["family1"], r["family2"])
        for r in records(root / manifest["excluded_families"], ("family1", "family2"))
    ]
    family_block = dict(zip(families, blocks))
    if int(manifest.get("dependency_block_conflicts", 0)) > 0 or any(
        a in family_block and b in family_block and family_block[a] != family_block[b] for a, b in exclusions
    ):
        raise ValueError("Sharing or ancestry dependence splits families across pedigree blocks")
    return exclusions
