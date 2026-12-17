"""Choose the quantitative IBD estimator before looking at effect estimates."""
import sqlite3

import numpy as np

from snipar import resources

TRIO_THRESHOLD = 0.90
DUO_THRESHOLD = 0.90


def choose(args, design, valid, trios, *, binary=False):
    """Return the selected fit and a serializable record of the decision.

    Denominators include every measured complete case in the structural roster.
    A duo falling back to an unphased sibling contrast cannot count toward the
    parental-origin threshold. No phenotype values or fitted SEs enter the rule.
    """
    ids = np.asarray(design.ids)[valid]
    n = len(ids)
    record = dict(measured=n, trio_threshold=TRIO_THRESHOLD, duo_threshold=DUO_THRESHOLD)

    def decision(method, reason):
        return dict(record, selected=method, reason=reason)

    if args.origin_resolved:
        return decision("explicit_origin", "requested origin weights")
    if any(
        (
            args.one_step,
            args.converged_nine,
            args.converged_components,
            args.converged_kernels,
            args.ibd_working_weights,
            args.ibd_working_se,
            args.trio_score != "adjusted",
            args.dense_trio_reml,
            args.duo_trio_denominator != "qr",
            args.pc_scores,
            args.ancestry_proportions,
            args.parental_pgs,
            args.moderators,
        )
    ):
        return decision("standard", "explicit fit or specialized analysis")
    if binary or design.metadata.get("copy_reference"):
        return decision("standard", "binary or recovered-copy analysis")
    if not n:
        return decision("standard", "no complete cases")

    with sqlite3.connect(args.design) as db:
        columns = {a[1] for a in db.execute("PRAGMA table_info(people)")}
        if "mode" not in columns:
            return decision("standard", "no family types in this cache")
        effective = "effective_mode" if "effective_mode" in columns else "mode"
        rows = db.execute(f"SELECT family,mode,{effective} FROM people ORDER BY person").fetchall()
        if len(rows) != len(valid):
            raise ValueError("Design roster and family types differ in length")
        families, structural, modes = map(np.asarray, zip(*rows))
        expected = structural[valid] == "trio"
        ntrio = int(expected.sum())
        nduo = int((modes[valid] == "duo").sum())
        record.update(trios=ntrio, effective_duos=nduo, trio_fraction=ntrio / n, duo_fraction=nduo / n)
        # A duo with missing phase can have effective_mode="sib". It still
        # has a typed parent. Use the structural design of this trait's
        # complete cases, independent of how the score matrices are stored.
        if np.all(structural[valid] == "sib"):
            return decision("sibling_only", "no genotyped parents among measured offspring")
        if args.materialize_scores:
            return decision("standard", "explicit score matrices for a parental design")
        if ntrio / n >= TRIO_THRESHOLD:
            if trios is None or ntrio < 4 or not np.array_equal(expected, np.isin(ids, trios["ids"])):
                return decision("standard", "complete-trio matrices unavailable or incomplete")
            return decision("trio_rich", "converge trio component and keep other family information")
        if nduo / n < DUO_THRESHOLD:
            return decision("standard", "mixed family composition")
        if "effective_mode" not in columns:
            return decision("standard", "no effective parental availability in this cache")
        if (
            args.grm is None
            and len(set(families)) != len(families)
            and design.metadata.get("sibling_contrast_cache") != 1
        ):
            return decision("standard", "origin fit with genotyped siblings requires an HBD design or --grm")
        cached = db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='origin_cross_pairs'")
        if not cached.fetchone():
            return decision("standard", "no origin columns, rebuild design with --origin-resolved")
        # Explicit pairs, sparse operators and assembly temporaries. The
        # automatic path should never force materialization on a tight budget.
        count = design.metadata.get("origin_cross_pairs")
        if count is None:
            count = db.execute("SELECT COUNT(*) FROM origin_cross_pairs").fetchone()[0]
        budget = resources.get_memory_budget()
        needed = 384 * int(count) + 8 * 14 * ntrio**2
        if args.grm is None:
            needed += int(design.metadata.get("contrast_extra_pairs", 0)) * 64
        record.update(origin_workspace_bytes=needed, available_bytes=int(budget))
        if needed > budget:
            return decision("standard", "insufficient memory for explicit origin matrices")
        return decision("origin", "duo-rich design with origin columns")


def informative(edges, valid):
    """Check resolved DD or DT directions on measured pairs, in bounded chunks."""
    seen = {4: np.zeros(3, dtype=bool), 5: np.zeros(4, dtype=bool)}
    for first in range(0, len(edges["i"]), 65536):
        sl = slice(first, first + 65536)
        measured = valid[edges["i"][sl]] & valid[edges["j"][sl]]
        for channel, present in seen.items():
            block = edges["q_origin"][sl][measured & (edges["chan"][sl] == channel), :4]
            if channel == 4:
                block = np.column_stack((block[:, 0], block[:, 1] + block[:, 2], block[:, 3]))
            present |= np.any(block != 0, axis=0)
            if present.sum() >= 2:
                return True
    return False
