"""Native segment-IBD score and matched IBD-only reference for joint SNP fits."""
from pathlib import Path

import numpy as np

from . import rdr
from .rdr_power import cli
from .rdr_reml_grm import load, validate_sibling_source


def fixed_operator(x, labels, scores, weights, contrast, *, dense_operator=None):
    """Materialize the weighted IBD numerator, projected off all fixed effects.

    The variance and sibling-correlation pilots are fixed before observing y.
    The separate IBD-only estimate uses the native phenotype-dependent weights.
    """
    n = len(x)
    contrast_weight = weights.get("contrast_reml", 0.0)
    if dense_operator is not None:
        # This matrix is owned by the caller and consumed here. No second
        # offspring-by-offspring matrix is needed to assemble the fixed anchor.
        out = dense_operator
        out *= contrast_weight
    elif contrast_weight:
        from .rdr_power.contrast import dense_contrast_operator
        out = dense_contrast_operator(contrast.contrasts, contrast.modes,
                                      contrast_weight * contrast.weights)
    else:
        out = np.zeros((n, n))
    for label, score in zip(labels, scores):
        weight = weights.get(label, 0.0)
        if not weight:
            continue
        for start in range(0, n, 192):
            stop = min(start + 192, n)
            part = score.matrix[start:stop].tocoo()
            out[start + part.row, part.col] += weight * part.data
            if score.basis is not None:
                low_rank = (weight * score.basis[start:stop]) @ score.correction
                out[start:stop] += low_rank @ score.basis.T

    from .rdr_snp_fit import project
    project(out, np.linalg.qr(x, mode="reduced")[0])
    return out


class IBDAnchor:
    """Cache immutable genotype data. Rebuild the IBD anchor for each deletion."""

    def __init__(self, design_path, grm_path):
        self.path = Path(design_path)
        design = rdr.load_design(self.path, memory=False)
        validate_sibling_source(grm_path, None, design.metadata)
        with np.load(grm_path, allow_pickle=False) as data:
            if ("mask_signature" not in data or
                    str(data["mask_signature"].item()) != design.metadata.get("mask_signature")):
                raise ValueError("IBD GRM and design need the same callable mask")
        self.kin, kin_ids = load(grm_path)
        self.kin_index = {person: i for i, person in enumerate(kin_ids)}
        self.trios = cli.read_trios(None, design)
        self.edges, family = cli.read_edges(self.path, design)
        block_names = np.asarray(design.block_names)
        self.family = dict(zip(design.ids, family))
        self.blocks = dict(zip(design.ids, block_names[design.blocks]))

    def validate_roster(self, ids, families, blocks):
        for person, family, block in zip(ids, families, blocks, strict=True):
            if (person not in self.kin_index or self.family.get(person) != family or
                    self.blocks.get(person) != block):
                raise ValueError("IBD and SNP inputs disagree on measured offspring, families or pedigree blocks")

    def for_roster(self, ids, y, x, family):
        """Return raw diploid IBD, fixed projected score and adaptive joint12 result."""
        ids = np.asarray(ids)
        if len(set(ids)) != len(ids) or any(self.family.get(p) != f or p not in self.kin_index
                                             for p, f in zip(ids, family, strict=True)):
            raise ValueError("Invalid or mismatched offspring roster for IBD")
        results, details = cli.estimate(
            self.path, self.edges, np.asarray(family), self.trios, ids, np.asarray(y),
            np.asarray(x), [.4, .1, .5], [.4, 0, 0, .6], (self.kin, self.kin_index),
            joint12=True, return_fixed_anchor=True,
        )
        native = results["joint12"]
        index = np.asarray([self.kin_index[p] for p in ids])
        metadata = dict(label="joint12", h2=native["h2"], se=native["working_se"],
                        components=list(details["fixed_weights"]), fixed_weights=details["fixed_weights"],
                        native_weights=native["weights"], strategy=details["joint12_strategy"])
        return self.kin[index][:, index], details["fixed_anchor"], metadata
