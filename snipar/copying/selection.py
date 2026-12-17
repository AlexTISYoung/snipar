"""Cross-chromosome screen for persistent variation in local ancestry.

Match controls on marker set, LD, source contrast, sibship size and
phasing quality. A rejection flags the limitations of a stable profile.
It does not measure admixture age or establish direct-effect calibration.
"""

from typing import NamedTuple, Optional

import numpy as np
from numba import njit

from ._donors import paint, refresh, switch_prior


class LocalAncestry(NamedTuple):
    """Source-1 fraction, mixed-source probability and raw heterozygosity per bin."""

    win: np.ndarray
    source: np.ndarray
    unlike: np.ndarray
    heterozygosity: np.ndarray


class SelectionScore(NamedTuple):
    """Adjacent-window covariance and mean, with training chromosome IDs."""

    lag: float
    mean: float
    training: frozenset


class ModelChoice(NamedTuple):
    """The profile switch is None for a flagged or unresolved family."""

    model: str
    shared: Optional[bool]
    p: float
    detected: bool
    nearest: Optional[int]
    score: SelectionScore
    centers: np.ndarray


@njit(cache=True)
def _window_scores(logs, switch, starts, sizes):
    # Marginalize both orientations of a 0 x 1 pair. Orientation
    # is unknown at the start of each bin. Pure pairs are symmetric.
    result = np.zeros((len(starts), logs.shape[1], 3))
    for i, start in enumerate(starts):
        for child in range(logs.shape[1]):
            v, w = 0.5, 0.5
            for t in range(start, start + sizes[i]):
                scores = logs[t, child]
                result[i, child, 0] += scores[0, 0] + scores[1, 0]
                result[i, child, 2] += scores[0, 1] + scores[1, 1]
                x = scores[0, 0] + scores[1, 1]
                y = scores[0, 1] + scores[1, 0]
                top = max(x, y)
                u = switch[t, child]
                f = ((1 - u) * v + u * w) * np.exp(x - top)
                g = ((1 - u) * w + u * v) * np.exp(y - top)
                result[i, child, 1] += np.log(f + g) + top
                v, w = f / (f + g), g / (f + g)
    return result


def local_ancestry(
    chromosome,
    groups,
    *,
    width=2.0,
    minimum=100,
    strength=0.55,
    switch=None,
    rate=90.0,
    mutation=0.0005,
    error=0.0005
):
    """Estimate local ancestry of the children using two reference groups.

    groups labels each reference haplotype (or each consecutive donor pair)
    0 or 1. Keep labels consistent across all chromosomes and controls.
    switch can be a scalar probability between typed heterozygotes or
    per-interval probabilities (markers, children). The default uses
    the same simulation-based phase-error model as predict. Recalibrate
    for a different marker set or phase caller.
    Exclude the target pedigree from both reference groups.

    Copy each observed sibling haplotype against each group separately.
    Aggregate bidirectional log scores in nonoverlapping bins of width cM
    containing at least minimum typed markers. Temper log likelihoods by
    strength and apply prior masses (1, 2, 1)/4 on 0, 1, 2 copies from
    group 1. Average the scores across children. These screening features
    are uncalibrated. Masked markers supply no ancestry evidence.
    """
    chromosome.validate()
    ref, h = chromosome.ref, chromosome.sibs
    c = h.shape[1]
    g = np.asarray(groups)
    if g.shape == (ref.shape[1] // 2,):
        g = np.repeat(g, 2)
    if g.shape != (ref.shape[1],) or not np.array_equal(np.unique(g), [0, 1]):
        raise ValueError("Label each donor haplotype or donor pair with one of two groups, 0 or 1.")
    if (
        not np.isfinite(width)
        or width <= 0
        or not 0 < strength <= 1
        or not isinstance(minimum, (int, np.integer))
        or minimum < 1
    ):
        raise ValueError("Check window width, marker minimum and strength.")
    typed = h[:, 0, 0] != 2
    cm = chromosome.cm[typed]
    if len(cm) < minimum:
        raise ValueError("Too few typed markers.")
    bins = np.floor((cm - cm[0]) / width).astype(np.int64)
    win, starts, sizes = np.unique(bins, return_index=True, return_counts=True)
    keep = sizes >= minimum
    if not keep.any():
        raise ValueError("No windows contain enough typed markers.")
    hazards = switch_prior(chromosome, refresh(chromosome.cm, rate), mutation, error, switch)
    sw = hazards[typed]
    if np.any(hazards[~typed]):
        # Integrate independent phase-switch parity over intervals that
        # contain masked markers. The first typed orientation is uniform.
        ix = np.flatnonzero(typed)
        sw[1:] = 0.5 * (
            1.0 - np.multiply.reduceat(1.0 - 2.0 * hazards[: ix[-1] + 1], ix[:-1] + 1, axis=0)
        )
    rho = refresh(cm, rate)
    observed = h[typed]
    logs = np.empty((*observed.shape, 2))
    for group in (0, 1):
        panel = np.ascontiguousarray(ref[np.ix_(typed, g == group)])
        weights = np.full(panel.shape[1], 1.0 / panel.shape[1])
        for child in range(c):
            for side in (0, 1):
                x = observed[:, child, side]
                logs[:, child, side, group] = paint(
                    panel, rho, x == 0, x == 1, weights, mutation, error
                ).score
        del panel
    ll = _window_scores(logs, sw, starts[keep], sizes[keep])
    probs = np.exp(np.maximum(strength * (ll - ll.max(axis=2, keepdims=True)), -40.0))
    probs[:, :, 1] *= 2.0
    probs /= probs.sum(axis=2, keepdims=True)
    means = probs.mean(axis=1)
    het = (observed[:, :, 0] != observed[:, :, 1]).mean(axis=1)
    hbar = np.add.reduceat(het, starts) / sizes
    return LocalAncestry(win[keep], means[:, 2] + 0.5 * means[:, 1], means[:, 1], hbar[keep])


def selection_score(training, *, held_out):
    """Compute a family's adjacent-window covariance on training chromosomes.

    training maps chromosome ID to local_ancestry output. Supply the
    prediction chromosome ID separately. Center across retained windows,
    never forming pairs spanning gaps or chromosome boundaries.
    """
    if not training or held_out in training:
        raise ValueError("Use only chromosomes other than the held-out chromosome.")
    parts = []
    for value in training.values():
        win = np.asarray(value.win)
        x = np.asarray(value.source, dtype=float)
        if (
            win.ndim != 1
            or win.dtype.kind not in "iu"
            or x.shape != win.shape
            or not len(win)
            or win[0] < 0
            or np.any(win[1:] <= win[:-1])
            or not np.all((x >= 0) & (x <= 1))
        ):
            raise ValueError("Expected increasing window IDs and source fractions in [0, 1].")
        parts.append((x, np.diff(win) == 1))
    values = np.concatenate([x for x, _ in parts])
    n = sum(int(ok.sum()) for _, ok in parts)
    if not n or len(values) < 4:
        raise ValueError("Need at least four windows including one adjacent pair.")
    mean = float(values.mean())
    total = 0.0
    for x, ok in parts:
        centered = x - mean
        total += (centered[:-1] * centered[1:])[ok].sum()
    return SelectionScore(float(total / n), mean, frozenset(training))


def select_model(training, *, held_out, controls, alpha=0.05):
    """Choose shared or parent-specific profiles, or flag a local model.

    controls maps 0, 1 and 2 to lists of selection_score results for
    independent matched families with respectively zero, one or two
    stable source-1 parents. Never use the target family or its relatives
    as controls. At alpha=.05 each group needs at least 19 controls for a
    nonzero chance of detecting changing ancestry.

    Use the largest conservative upper rank across all three groups.
    A positive screen selects 'local' for further analysis. Without a
    positive screen the nearest control median of the genome-wide mean
    selects 'shared' for two same-source parents or 'separate' for an
    inter-source cross. Ties and unresolved control medians give 'defer'.
    Pass shared=choice.shared to predict only when it is not None.
    The local flag does not itself fit an admixture model or justify
    changing an estimator in a family GWAS. For a model specific to a
    balanced 75:25 by 25:75 history additionally require nearest == 1.
    """
    if not 0 < alpha < 1 or set(controls) != {0, 1, 2}:
        raise ValueError("Supply 0 < alpha < 1 and all three stable control groups.")
    score = selection_score(training, held_out=held_out)
    centers = np.empty(3)
    p = 0.0
    for group in range(3):
        ref = list(controls[group])
        if not ref or any(
            not isinstance(s, SelectionScore)
            or s.training != score.training
            or not np.isfinite(s.lag)
            or not 0 <= s.mean <= 1
            for s in ref
        ):
            raise ValueError("Supply matched control scores from the same training chromosomes.")
        if 1 / (len(ref) + 1) > alpha:
            raise ValueError("Too few controls in a group to reach the specified alpha.")
        p = max(p, (1 + sum(s.lag >= score.lag for s in ref)) / (1 + len(ref)))
        centers[group] = np.median([s.mean for s in ref])
    distance = abs(centers - score.mean)
    closest = np.flatnonzero(distance == distance.min())
    nearest = int(closest[0]) if len(closest) == 1 and np.all(np.diff(centers) > 0) else None
    detected = p <= alpha
    if detected:
        model, shared = "local", None
    elif nearest is None:
        model, shared = "defer", None
    else:
        shared = nearest != 1
        model = "shared" if shared else "separate"
    return ModelChoice(model, shared, float(p), bool(detected), nearest, score, centers)
