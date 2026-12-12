"""Native segment-IBD score and matched IBD-only reference for joint SNP fits."""
from pathlib import Path
import sqlite3

import numpy as np
from scipy import sparse

from . import rdr
from .rdr_power import cli
from .rdr_reml_grm import load, validate_sibling_source
from .rdr_power.bank import BASIC
from .rdr_power.converged import BlockREML
from .rdr_power.he_reml import read_fixed
from .rdr_power.sibship import SibshipDesign
from .rdr_power.quadratic import Quadratic


def fixed_operator(x, labels, scores, weights, contrast, *, dense_operator=None, weighted=None):
    """Materialize the weighted IBD numerator, projected off all fixed effects.

    Weights are supplied by the caller. Each score acts on the same roster.
    """
    n = len(x)
    contrast_weight = weights.get("contrast_reml", 0.0)
    if weighted is not None:
        # This already contains the weighted between-family scores and
        # sibling contrast. Other scores remain sparse plus low rank.
        out = weighted
    elif dense_operator is not None:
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
        if weighted is not None and score is None and label in BASIC[1:7]:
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


class SiblingAnchor:
    """Rebuild a converged sibship score and optional externally weighted HE scores per roster."""

    def __init__(self, weights, edges):
        self.weights = weights
        self.between = {}
        if edges is None:
            return
        n = len(edges["ids"])
        for name, weight in weights.items():
            if not weight or name == "sibling_reml":
                continue
            use = edges["chan"] == BASIC.index(name)
            i, j = edges["i"][use], edges["j"][use]
            q = edges["q"][use]
            self.between[name] = tuple(
                sparse.csr_matrix((v, (i, j)), shape=(n, n)) for v in (q, q * edges["r"][use])
            )

    def fit(self, path, ids, order, y, x):
        fixed = np.column_stack((np.ones(len(y)), x))
        e = y - fixed @ np.linalg.lstsq(fixed, y, rcond=None)[0]
        vp = e @ e / len(y)
        if vp <= 0 or not np.isfinite(vp):
            raise ValueError("Invalid eligible-roster phenotype variance")
        scores, values = {}, {}
        if self.weights["sibling_reml"]:
            groups = SibshipDesign.from_sqlite(path, ids).groups
            if not groups:
                raise ValueError("The sibling REML anchor requires measured siblings")
            fit = BlockREML(groups, fixed, y).fit((.4, .1, .5), ("a", "h", "e"), return_kernel=True)
            if not fit["converged"]:
                raise ValueError("The whole-sibship likelihood failed to converge")
            scores["sibling_reml"] = fit["kernel"]
            values["sibling_reml"] = float(fit["coefficients"]["a"] / vp)
        for name, (q, qr) in self.between.items():
            retained = q[order][:, order]
            stage = float(qr[order][:, order].sum())
            if abs(stage) < 1e-14:
                raise ValueError(f"Missing between-family first stage for {name}")
            scores[name] = Quadratic(((retained + retained.T) / (2 * stage)).tocsr())
            values[name] = float(e @ (retained @ e) / (stage * vp))
        root = sum(self.weights[name] * value for name, value in values.items())
        anchor = fixed_operator(fixed, list(scores), list(scores.values()), self.weights, None)
        return anchor, root, values


class _RosterView:
    """Index the verified symmetric diploid CSR without copying either axis.

    Only paired indexing and rectangular row slabs are required downstream.
    The source has already passed the symmetry check in reml_grm.load.
    """

    def __init__(self, source, order):
        self.source = source
        self.order = order
        self.shape = (len(order), len(order))

    @property
    def T(self):
        return self

    def __getitem__(self, key):
        i, j = (self.order[v] for v in key)
        if i.ndim == j.ndim == 2 and i.shape[1] == j.shape[0] == 1:
            return self.source[i[:, 0]][:, j[0]].toarray()
        return np.asarray(self.source[i, j]).reshape(np.broadcast_shapes(i.shape, j.shape))

    def matmat(self, rhs):
        expanded = np.zeros((self.source.shape[0], rhs.shape[1]))
        expanded[self.order] = rhs
        return (self.source@expanded)[self.order]


class IBDAnchor:
    """Cache immutable genotype data. Rebuild the IBD anchor for each deletion."""

    def __init__(self, design_path, grm_path, *, compressed_working_gram=False,
                 anchor="joint12", weights_path=None):
        self.anchor = anchor
        if anchor not in ("joint12", "joint12-native", "sibling", "sibling_one_parent", "sibling_all_between"):
            raise ValueError("Unknown IBD anchor")
        needs_weights = anchor in ("sibling_one_parent", "sibling_all_between")
        if needs_weights != (weights_path is not None):
            raise ValueError("A sibling plus HE anchor requires a matching fixed-weight manifest")
        self.weight_manifest = read_fixed(Path(weights_path), "qr") if needs_weights else None
        if needs_weights and anchor not in self.weight_manifest["weights"]:
            raise ValueError(f"Missing {anchor} in the fixed-weight manifest")
        self.compressed_working_gram = compressed_working_gram
        self.path = Path(design_path)
        design = rdr.load_design(self.path, memory=False)
        validate_sibling_source(grm_path, None, design.metadata)
        with np.load(grm_path, allow_pickle=False) as data:
            if ("mask_signature" not in data or
                    str(data["mask_signature"].item()) != design.metadata.get("mask_signature")):
                raise ValueError("IBD GRM and design need the same callable mask")
        self.kin, kin_ids = load(grm_path)
        self.kin_index = {person: i for i, person in enumerate(kin_ids)}
        self.design_index = {person: i for i, person in enumerate(design.ids)}
        if anchor == "sibling":
            with sqlite3.connect(self.path.resolve().as_uri() + "?mode=ro", uri=True) as db:
                family = [row[0] for row in db.execute("SELECT family FROM people ORDER BY person")]
            self.sibling = SiblingAnchor({"sibling_reml": 1.}, None)
        elif needs_weights:
            edges, family = cli.read_edges(self.path, design)
            self.sibling = SiblingAnchor(self.weight_manifest["weights"][anchor], edges)
        else:
            self.trios = cli.read_trios(None, design)
            self.edges, family = cli.read_edges(self.path, design, stream=True)
        block_names = np.asarray(design.block_names)
        self.family = dict(zip(design.ids, family))
        self.blocks = dict(zip(design.ids, block_names[design.blocks]))

    def validate_roster(self, ids, families, blocks):
        for person, family, block in zip(ids, families, blocks, strict=True):
            if (person not in self.kin_index or self.family.get(person) != family or
                    self.blocks.get(person) != block):
                raise ValueError("IBD and SNP inputs disagree on measured offspring, families or pedigree blocks")

    def for_roster(self, ids, y, x, family, *, lazy=False, matrix_free=False):
        """Return diploid IBD, the projected score and the matching IBD-only fit."""
        ids = np.asarray(ids)
        if len(set(ids)) != len(ids) or any(self.family.get(p) != f or p not in self.kin_index
                                             for p, f in zip(ids, family, strict=True)):
            raise ValueError("Invalid or mismatched offspring roster for IBD")
        index = np.asarray([self.kin_index[p] for p in ids])
        def matrix():
            if len(index) == self.kin.shape[0] and np.array_equal(index, np.arange(len(index))):
                return self.kin
            return _RosterView(self.kin, index) if lazy else self.kin[index][:, index]

        if self.anchor not in ("joint12", "joint12-native"):
            order = np.asarray([self.design_index[p] for p in ids])
            operator, root, values = self.sibling.fit(self.path, ids, order, np.asarray(y), np.asarray(x))
            meta = dict(label=self.anchor, h2=root, components=values, fixed_weights=self.sibling.weights)
            if self.weight_manifest:
                meta["weights_sha256"] = self.weight_manifest["sha256"]
            return matrix(), operator, meta
        results, details = cli.estimate(
            self.path, self.edges, np.asarray(family), self.trios, ids, np.asarray(y),
            np.asarray(x), [.4, .1, .5], [.4, 0, 0, .6], (self.kin, self.kin_index),
            joint12=True, return_fixed_anchor=True,
            native_anchor=self.anchor == "joint12-native",
            matrix_free_anchor=matrix_free,
            **({"compressed_working_gram": True} if self.compressed_working_gram else {}),
        )
        native = results["joint12"]
        metadata = dict(label=self.anchor, h2=native["h2"], se=native["working_se"],
                        components=list(details["fixed_weights"]), fixed_weights=details["fixed_weights"],
                        native_weights=native["weights"], strategy=details["joint12_strategy"])
        return matrix(), details["fixed_anchor"], metadata
