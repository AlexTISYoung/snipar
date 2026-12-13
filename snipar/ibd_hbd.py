"""Joint full-sibling autozygosity and physical segregation HMM.

A state comprises a labelled identity partition of the four parental
homologs, each child's relative paternal and maternal transmissions and,
for phased data, a phase bit per observed person. The first child's
transmitted copies anchor each side. See docs/ibd_hbd.rst for assumptions.
"""

from functools import lru_cache
from itertools import combinations, product
import math
from typing import NamedTuple

import numpy as np
from numba import njit


def _canonical(values):
    labels = {}
    return tuple(labels.setdefault(k, len(labels)) for k in values)


PARTITIONS = tuple(sorted({_canonical(v) for v in product(range(4), repeat=4)}))
N_PART = len(PARTITIONS)


def partition_prior(cross=0.03, within=0.009, multiple=0.001):
    """Exchangeable working probabilities for a single between-parent match,
    a single within-parent match and more complex states, respectively.
    Specify three zeros to recover the unrelated-founder restriction.
    """
    mass = np.asarray([1.0 - cross - within - multiple, cross, within, multiple])
    if not np.all(np.isfinite(mass)) or np.any(mass < 0):
        raise ValueError("Invalid prior probabilities for parental identity")
    levels = []
    for a, b, c, d in PARTITIONS:
        k = len({a, b, c, d})
        levels.append(0 if k == 4 else (2 if a == b or c == d else 1) if k == 3 else 3)
    return (mass / np.bincount(levels))[levels]


class HBDResult(NamedTuple):
    """Marker posteriors. Pair order is supplied by the caller.

    The first two outputs describe physical parental transmissions.
    The next two concern common descent (F and R). The final three describe
    the dosage of the missing parent or the average of two missing parents:
    its expectation, coefficient of the frequency for unobserved ancestral
    copies, and number of observed physical parental copies.
    """

    hard_ibd: np.ndarray
    ibd_posterior: np.ndarray
    autozygosity: np.ndarray
    relatedness: np.ndarray
    dosage: np.ndarray
    unobserved: np.ndarray
    observed: np.ndarray


class FamilyPosteriors(NamedTuple):
    """Joint-fit marginals, in input haplotype order, for a family with a typed parent.

    parents[marker] gives F_father, F_mother, R_father_mother and the
    probability of at least one cross-parent match. matches[marker] gives
    each match probability in father-major order (00, 01, 10, 11).
    phase[marker, child] gives Pr(first child haplotype is paternal),
    Pr(father transmitted his first haplotype), and the same for mother.
    Missing parents produce NaN for the corresponding fields. Unphased
    input has no haplotype coordinates, so matches and phase have zero rows.
    """

    parents: np.ndarray
    matches: np.ndarray
    phase: np.ndarray


class _Structure(NamedTuple):
    picks: np.ndarray
    moves: np.ndarray
    classes: np.ndarray
    transmissions: np.ndarray
    f: np.ndarray
    r: np.ndarray
    masks: np.ndarray
    counts: np.ndarray
    dosage: np.ndarray
    missing: np.ndarray
    observed: np.ndarray
    untyped: np.ndarray
    compatible: np.ndarray
    n_ancestral: np.ndarray


@lru_cache(maxsize=24)
def _structure(n, phased, typed):
    # h is the low 2*(n-1) transmission bits followed by the ordered
    # haplotype slots of children and then of any observed parents.
    parents = np.flatnonzero(typed)
    nq = 2 * (n - 1)
    people = n + len(parents)
    nh = 1 << (nq + (people if phased else 0))
    h = np.arange(nh)
    slots = np.zeros((nh, people), dtype=np.int8)
    if phased:
        slots[:] = (h[:, None] >> (nq + np.arange(people))) & 1
    transmit = np.zeros((nh, n, 2), dtype=np.int8)
    transmit[:, 1:] = ((h[:, None] >> np.arange(nq)) & 1).reshape(nh, n - 1, 2)
    transmit[:, :, 1] += 2
    picks = np.zeros((nh, people, 2), dtype=np.int8)
    picks[:, :n] = transmit
    for i, side in enumerate(parents):
        picks[:, n + i] = [2 * side, 2 * side + 1]
    picks[slots == 1] = picks[slots == 1, ::-1]
    # A crossover in child 1 changes the reference, toggling all relative
    # choices on that side, the observed parent's slot and the partition.
    moves = []
    for child in range(n):
        for side in range(2):
            permutation = np.arange(N_PART)
            if child == 0:
                change = sum(1 << (2 * i + side) for i in range(n - 1))
                order = [0, 1, 2, 3]
                q = 2 * side
                order[q : q + 2] = [q + 1, q]
                permutation = np.asarray(
                    [PARTITIONS.index(_canonical(v[i] for i in order)) for v in PARTITIONS]
                )
                if phased and typed[side]:
                    change |= 1 << (nq + n + int(sum(typed[:side])))
            else:
                change = 1 << (2 * (child - 1) + side)
            moves.append(((h ^ change)[:, None] * N_PART + permutation).ravel())
    if phased:
        for i in range(people):
            moves.append(((h ^ (1 << (nq + i)))[:, None] * N_PART + np.arange(N_PART)).ravel())
    moves = np.asarray(moves, dtype=np.int32)
    lineage = np.array(PARTITIONS, dtype=np.int8)[:, transmit].transpose(1, 0, 2, 3)
    f = lineage[:, :, :, 0] == lineage[:, :, :, 1]
    r, t = [], []
    for i, j in combinations(range(n), 2):
        r.append((lineage[:, :, i, :, None] == lineage[:, :, j, None, :]).sum(axis=(2, 3)))
        t.append((transmit[:, i, :] == transmit[:, j, :]).sum(axis=1))
    tx, classes = np.unique(np.asarray(t, dtype=np.int8).T, axis=0, return_inverse=True)
    # Each class of ancestral copies is a bit mask over four physical
    # homologs. Count it once in the likelihood and with multiplicity for
    # the parental genotype target.
    masks = np.zeros((N_PART, 4), dtype=np.int8)
    target = np.repeat([int(not k) for k in typed], 2).astype(float)
    if not any(typed):
        target *= 0.5
    dosage = np.zeros((N_PART, 4))
    n_ancestral = np.zeros(N_PART, dtype=np.int8)
    counts = np.zeros((N_PART, 16), dtype=np.int8)
    compatible = np.zeros((N_PART, 16), dtype=np.int8)
    for p, part in enumerate(PARTITIONS):
        n_ancestral[p] = k = 1 + max(part)
        for j, group in enumerate(part):
            masks[p, group] |= 1 << j
            dosage[p, group] += target[j]
        for a in range(16):
            bits = [(a >> j) & 1 for j in range(4)]
            if all(part[j] != part[l] or bits[j] == bits[l] for j, l in combinations(range(4), 2)):
                counts[p, a] = sum(bits[part.index(x)] for x in range(k))
                compatible[p, a] = 1
    observed_mask = np.bitwise_or.reduce(1 << picks.reshape(nh, -1), axis=1)
    missing = np.zeros((nh, N_PART))
    for j in range(4):
        missing += ((observed_mask[:, None] & masks[:, j]) == 0) * dosage[:, j]
    observed = np.asarray([int(v).bit_count() for v in observed_mask], dtype=np.int8)
    return _Structure(
        picks.reshape(nh, -1),
        moves,
        classes.ravel(),
        tx,
        f.reshape(-1, n),
        np.stack(r, axis=-1).reshape(nh * N_PART, -1).astype(np.int8),
        masks,
        counts,
        dosage,
        missing,
        observed,
        target,
        compatible,
        n_ancestral,
    )


def workspace_bytes(n, m, phased=True, n_parents=0, family_posteriors=False):
    """Conservative per-worker scratch, including trace, local calls and output."""
    states = N_PART << (2 * (n - 1) + (n + n_parents if phased else 0))
    extra = 32 * states + m * (32 + 12 * n) if family_posteriors else 0
    return states * (8 * (2 * math.isqrt(m) + 16) + 160) + m * (192 + 32 * math.comb(n, 2)) + 65536 + extra


def _family_indicators(s, n, phased, typed):
    """Express each event in observed haplotype slots, never the anchor's labels."""
    # The two relative transmission bits per non-anchor child and the n
    # child phase bits precede the typed parents' phase bits in h. Only
    # the last bits are needed to put ancestral matches in input order.
    offset = 3 * n - 2
    parent_slots = s.picks[::(1 << offset)]
    table = np.empty((len(parent_slots), N_PART, 8), np.uint8)
    phase = np.zeros((len(s.picks) if phased else 0, n, 3), np.uint8)
    for slot, row in enumerate(parent_slots):
        paternal = row[2*n:2*n+2] if typed[0] else [0, 1]
        maternal = row[-2:] if typed[1] else [2, 3]
        for p, part in enumerate(PARTITIONS):
            a, b, c, d = part
            matched = [part[i] == part[j] for i in paternal for j in maternal]
            table[slot, p] = [a == b, c == d, sum(matched), any(matched), *matched]
    if phased:
        kids = s.picks[:, :2*n].reshape(-1, n, 2)
        phase[:, :, 0] = kids[:, :, 0] < 2
        if typed[0]:
            phase[:, :, 1] = kids.min(axis=2) == s.picks[:, 2*n, None]
        if typed[1]:
            phase[:, :, 2] = kids.max(axis=2) == s.picks[:, -2, None]
    return table, phase


@njit(cache=True)
def _move(v, temp, moves, change, renew, prior, backward):
    # A product of sparse binary transitions followed by rank-one
    # partition renewal. Reverse the order when applying the adjoint.
    if backward:
        for offset in range(0, len(v), N_PART):
            z = 0.0
            for p in range(N_PART):
                z += prior[p] * v[offset + p]
            for p in range(N_PART):
                v[offset + p] = (1.0 - renew) * v[offset + p] + renew * z
    a, b = v, temp
    for j in range(len(change)):
        k = len(change) - j - 1 if backward else j
        x = change[k]
        if x > 0:
            for i in range(len(v)):
                b[i] = (1.0 - x) * a[i] + x * a[moves[k, i]]
            a, b = b, a
    if not backward:
        for offset in range(0, len(v), N_PART):
            z = 0.0
            for p in range(N_PART):
                z += a[offset + p]
            for p in range(N_PART):
                a[offset + p] = (1.0 - renew) * a[offset + p] + renew * z * prior[p]
    v[:] = a


@njit(cache=True)
def _move_log(v, temp, moves, change, renew, log_pi, backward):
    """The same sparse transition and its transpose in log probabilities.

    On a flat map one parent may have no possible crossover for a long
    stretch. Normalizing within markers alone can then lose a state that
    is unlikely on the left but strongly supported by data on the right.
    """
    keep = np.log1p(-renew)
    replace = np.log(renew) if renew > 0. else -np.inf
    if backward and renew > 0.:
        for offset in range(0, len(v), N_PART):
            total = -np.inf
            for p in range(N_PART):
                total = np.logaddexp(total, log_pi[p] + v[offset + p])
            for p in range(N_PART):
                v[offset + p] = np.logaddexp(keep + v[offset + p], replace + total)
    a, b = v, temp
    for j in range(len(change)):
        k = len(change) - j - 1 if backward else j
        x = change[k]
        if x > 0.:
            stay, flip = np.log1p(-x), np.log(x)
            for i in range(len(v)):
                b[i] = np.logaddexp(stay + a[i], flip + a[moves[k, i]])
            a, b = b, a
    if not backward and renew > 0.:
        for offset in range(0, len(v), N_PART):
            total = -np.inf
            for p in range(N_PART):
                total = np.logaddexp(total, a[offset + p])
            for p in range(N_PART):
                a[offset + p] = np.logaddexp(keep + a[offset + p], replace + total + log_pi[p])
    v[:] = a


@njit(cache=True)
def _phased_emission(s, gt, freq, err, weight, likelihood, dosage, compute_mean):
    # Encode counts of zeros and ones as n0 + 16*n1. Each partition
    # factors over its distinct ancestral chromosomes, including missing
    # observations. At most twelve alleles occur in a family here.
    prob = np.empty(256)
    complementary = np.empty(256)
    typed = len(gt) > 2 * s.f.shape[1] and weight > 0.0 and weight < 1.0
    mean = np.empty(256)
    for u in range(len(gt) + 1):
        for w in range(len(gt) + 1 - u):
            p1 = freq * err**u * (1 - err) ** w
            p0 = (1.0 - freq) * (1 - err) ** u * err**w
            prob[u + 16 * w] = (p0 + p1) ** weight
            if typed:
                complementary[u + 16 * w] = (p0 + p1) ** (1.0 - weight)
            mean[u + 16 * w] = p1 / (p0 + p1)
    counts = np.zeros(16, dtype=np.int64)
    for h in range(len(s.picks)):
        counts[1] = counts[2] = counts[4] = counts[8] = 0
        for j in range(len(gt)):
            if gt[j] >= 0:
                counts[1 << s.picks[h, j]] += 1 if gt[j] == 0 else 16
        for q in (3, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15):
            b = q & (-q)
            counts[q] = counts[b] + counts[q - b]
        # Only downweight allele-frequency evidence for LD. For an observed
        # parental copy the match between its call and transmissions from
        # that physical copy is informative conditional on the parent.
        # Restore this factor once, keeping the identity prior tempered.
        # The marginal likelihood of the typed parent alone is constant
        # across the phase and inheritance states, hence cancels.
        conditional = 1.0
        if typed:
            for j in range(2 * s.f.shape[1], len(gt)):
                if gt[j] >= 0:
                    conditional *= complementary[counts[1 << s.picks[h, j]]]
        for p in range(N_PART):
            v = conditional
            d = 0.0
            for group in range(s.n_ancestral[p]):
                ix = counts[s.masks[p, group]]
                v *= prob[ix]
                if compute_mean:
                    d += s.dosage[p, group] * mean[ix]
            likelihood[N_PART * h + p] = v
            if compute_mean:
                dosage[N_PART * h + p] = d


@njit(cache=True)
def _dosage_emission(s, gt, freq, err, weight, likelihood, dosage, compute_mean):
    # Unphased observation: sum over the two orderings of a heterozygote.
    a, b = 1.0 - err, err
    obs = np.array([[a * a, a * b, b * b], [2 * a * b, a * a + b * b, 2 * a * b], [b * b, a * b, a * a]])
    prob = np.empty((N_PART, 16))
    target = np.zeros(16)
    for x in range(16):
        for j in range(4):
            target[x] += ((x >> j) & 1) * s.untyped[j]
        for p in range(N_PART):
            k = s.counts[p, x]
            prob[p, x] = s.compatible[p, x] * freq**k * (1.0 - freq) ** (s.n_ancestral[p] - k)
    values = np.empty(16)
    for h in range(len(s.picks)):
        for x in range(16):
            v = 1.0
            for j in range(len(gt)):
                if gt[j] >= 0:
                    g = ((x >> s.picks[h, 2 * j]) & 1) + ((x >> s.picks[h, 2 * j + 1]) & 1)
                    v *= obs[gt[j], g]
            values[x] = v
        for p in range(N_PART):
            v = d = 0.0
            for x in range(16):
                z = prob[p, x] * values[x]
                v += z
                if compute_mean:
                    d += z * target[x]
            likelihood[N_PART * h + p] = v**weight
            if compute_mean:
                dosage[N_PART * h + p] = d / v


@njit(cache=True)
def _step(
    s,
    calls,
    phased,
    t,
    freq,
    err,
    weight,
    changes,
    renewal,
    pi,
    alpha,
    tmp,
    likelihood,
    dosage,
    compute_mean,
    log_space,
    log_pi,
):
    if t:
        if log_space:
            _move_log(alpha, tmp, s.moves, changes[t - 1], renewal[t - 1], log_pi, False)
        else:
            _move(alpha, tmp, s.moves, changes[t - 1], renewal[t - 1], pi, False)
    if phased:
        _phased_emission(s, calls[t], freq[t], err[t], weight[t], likelihood, dosage, compute_mean)
    else:
        _dosage_emission(s, calls[t], freq[t], err[t], weight[t], likelihood, dosage, compute_mean)
    if log_space:
        for i in range(len(alpha)):
            alpha[i] += np.log(likelihood[i])
        peak = alpha.max()
        if not np.isfinite(peak):
            raise ValueError("No possible state in the family HBD model")
        alpha -= peak
        return
    z = 0.0
    for i in range(len(alpha)):
        alpha[i] *= likelihood[i]
        z += alpha[i]
    if not np.isfinite(z) or z <= 0:
        raise FloatingPointError("Lost forward mass in the family HBD model")
    for i in range(len(alpha)):
        alpha[i] /= z


@njit(cache=True, nogil=True)
def _smooth(s, calls, phased, freq, err, weight, changes, renewal, pi, edges, block,
            parent_events, child_events, log_space=False):
    m = len(calls)
    states = len(s.r)
    blocks = (m + block - 1) // block
    checkpoints = np.empty((blocks, states))
    trace = np.empty((block, states))
    scratch = np.empty(states)
    alpha = np.empty(states)
    back = np.ones(states)
    emission = np.empty(states)
    dosage = np.empty(states)
    log_pi = np.empty(N_PART)
    for p in range(N_PART):
        log_pi[p] = np.log(pi[p]) if pi[p] > 0. else -np.inf
    if log_space:
        back[:] = 0.
    for i in range(states):
        alpha[i] = log_pi[i % N_PART] if log_space else pi[i % N_PART] / len(s.picks)
    for t in range((blocks - 1) * block):
        if t % block == 0:
            checkpoints[t // block] = alpha
        _step(
            s,
            calls,
            phased,
            t,
            freq,
            err,
            weight,
            changes,
            renewal,
            pi,
            alpha,
            scratch,
            emission,
            dosage,
            False,
            log_space,
            log_pi,
        )
    checkpoints[-1] = alpha

    hard = np.empty((len(edges), m), np.int8)
    post = np.empty((len(edges), m, 3), np.float32)
    auto = np.empty((s.f.shape[1], m), np.float32)
    cross = np.empty((len(edges), m), np.float32)
    moments = np.empty((3, m), np.float32)
    # Accumulate on the existing smoothed state probabilities. This adds
    # no HMM states and needs no chromosome-length state history.
    export = len(parent_events) > 0
    shift = 3 * len(auto) - 2
    ancestry = np.empty((m if export else 0, 8), np.float32)
    orientation = np.empty((m if export and phased else 0, len(auto), 3), np.float32)
    mass = np.empty((len(parent_events), N_PART))
    origin = np.empty((len(auto), 3))
    class_mass = np.empty(len(s.transmissions))
    f = np.empty(len(auto))
    r = np.empty(len(edges))
    tx = np.empty((len(edges), 3))
    for b in range(blocks - 1, -1, -1):
        start, stop = b * block, min(m, (b + 1) * block)
        alpha[:] = checkpoints[b]
        for t in range(start, stop):
            _step(
                s,
                calls,
                phased,
                t,
                freq,
                err,
                weight,
                changes,
                renewal,
                pi,
                alpha,
                scratch,
                emission,
                dosage,
                False,
                log_space,
                log_pi,
            )
            trace[t - start] = alpha
        for t in range(stop - 1, start - 1, -1):
            if phased:
                _phased_emission(s, calls[t], freq[t], err[t], weight[t], emission, dosage, True)
            else:
                _dosage_emission(s, calls[t], freq[t], err[t], weight[t], emission, dosage, True)
            f[:] = 0.0
            r[:] = 0.0
            tx[:] = 0.0
            class_mass[:] = 0.0
            if export:
                mass[:] = 0.
                origin[:] = 0.
            z = zback = d = u = count = 0.0
            peak = -np.inf
            if log_space:
                for i in range(states):
                    peak = max(peak, trace[t - start, i] + back[i])
                zback = -np.inf
            for h in range(len(s.picks)):
                total = 0.0
                for p in range(N_PART):
                    i = N_PART * h + p
                    w = (np.exp(trace[t - start, i] + back[i] - peak) if log_space
                         else trace[t - start, i] * back[i])
                    total += w
                    if export:
                        mass[h >> shift, p] += w
                    d += w * dosage[i]
                    u += w * s.missing[h, p]
                    for j in range(len(f)):
                        if s.f[i, j]:
                            f[j] += w
                    for j in range(len(edges)):
                        r[j] += w * s.r[i, edges[j]]
                    # Exclude unreachable partitions in the outbred limit.
                    if log_space:
                        back[i] = back[i] + np.log(emission[i]) if pi[p] > 0.0 else -np.inf
                        zback = max(zback, back[i])
                    else:
                        back[i] = back[i] * emission[i] if pi[p] > 0.0 else 0.0
                        zback += back[i]
                count += total * s.observed[h]
                if export and phased:
                    for child in range(len(auto)):
                        for k in range(3):
                            origin[child, k] += total * child_events[h, child, k]
                class_mass[s.classes[h]] += total
                z += total
            if log_space:
                if not (np.isfinite(zback) and z > 0.):
                    raise ValueError("No supported posterior state in the family HBD model")
            elif not (z > 1.e-180 and zback > 0.):
                raise FloatingPointError("Poor overlap of forward and backward probabilities")
            best = class_mass.argmax()
            for j in range(len(edges)):
                for k in range(len(class_mass)):
                    tx[j, s.transmissions[k, edges[j]]] += class_mass[k]
                hard[j, t] = s.transmissions[best, edges[j]]
                cross[j, t] = 0.5 * r[j] / z
                for k in range(3):
                    post[j, t, k] = tx[j, k] / z
            for j in range(len(f)):
                auto[j, t] = f[j] / z
            if export:
                for k in range(8):
                    value = 0.
                    for slot in range(len(mass)):
                        for p in range(N_PART):
                            value += mass[slot, p] * parent_events[slot, p, k]
                    ancestry[t, k] = value / z
                if phased:
                    for child in range(len(auto)):
                        for k in range(3):
                            orientation[t, child, k] = origin[child, k] / z
            moments[0, t], moments[1, t], moments[2, t] = d / z, u / z, count / z
            if t:
                if log_space:
                    back -= zback
                    _move_log(back, scratch, s.moves, changes[t - 1], renewal[t - 1], log_pi, True)
                else:
                    for i in range(states):
                        back[i] /= zback
                    _move(back, scratch, s.moves, changes[t - 1], renewal[t - 1], pi, True)
    return hard, post, auto, cross, moments, ancestry, orientation


def infer_hbd_family(
    children,
    pairs,
    freqs,
    genetic_map,
    *,
    father=None,
    mother=None,
    switches=None,
    allele_error=0.0005,
    weights=None,
    prior=None,
    tract_cm=12.5,
    renewal_map=None,
    block_size=None,
    family_posteriors=False,
):
    """Joint HBD and inheritance for two to four full siblings.

    children is (children, markers, 2) for phased alleles or (children,
    markers) for dosages, with -1 for missing. Parents have the same axes
    except the first. pairs indexes the child rows. Use one cM vector or
    two (paternal and maternal). switches is a probability per interval
    for each child, then each typed parent, father first. renewal_map
    is the scale for changes in older parental identity, distinct from
    the current meioses. It defaults to the mean parental map. Returns
    HBDResult, or (HBDResult, FamilyPosteriors) when family_posteriors=True
    and at least one parent is genotyped.
    """
    children = np.asarray(children)
    if children.ndim not in (2, 3) or children.ndim == 3 and children.shape[2] != 2:
        raise ValueError("Expected phased alleles or dosage genotypes")
    n, m = children.shape[:2]
    if not 2 <= n <= 4 or not m:
        raise ValueError("The exact family HBD model takes two to four siblings and at least one marker")
    phased = children.ndim == 3
    typed = tuple(p is not None for p in (father, mother))
    if family_posteriors and not any(typed):
        raise ValueError("Family posteriors require at least one genotyped parent")
    people = n + sum(typed)
    all_calls = np.stack([*children, *(p for p in (father, mother) if p is not None)])
    if not np.isin(all_calls, (-1, 0, 1) if phased else (-1, 0, 1, 2)).all():
        raise ValueError("Expected biallelic calls, using -1 for missing alleles or genotypes")
    calls = np.ascontiguousarray(np.swapaxes(all_calls, 0, 1).reshape(m, -1), dtype=np.int8)
    pairs = np.asarray(pairs)
    possible = list(combinations(range(n), 2))
    if (
        pairs.ndim != 2
        or pairs.shape[1] != 2
        or pairs.dtype.kind not in "iu"
        or not len(pairs)
        or (pairs < 0).any()
        or (pairs >= n).any()
        or np.any(pairs[:, 0] == pairs[:, 1])
    ):
        raise ValueError("Expected sibling row pairs")
    edges = np.asarray([possible.index(tuple(sorted(pair))) for pair in pairs], dtype=np.intp)
    freq = np.asarray(freqs, dtype=float)
    cm = np.broadcast_to(np.asarray(genetic_map, dtype=float), (2, m))
    w = np.ones(m) if weights is None else np.asarray(weights, dtype=float)
    error = np.broadcast_to(np.asarray(allele_error, dtype=float), (m,))
    pi = partition_prior() if prior is None else np.asarray(prior, dtype=float)
    if (
        freq.shape != (m,)
        or w.shape != (m,)
        or not np.all((freq >= 0) & (freq <= 1))
        or not np.all((error >= 0) & (error <= 0.5))
        or not np.all((w >= 0) & (w <= 1))
        or not np.all(np.isfinite(cm))
        or np.any(np.diff(cm) < 0)
        or pi.shape != (N_PART,)
        or not np.isclose(pi.sum(), 1.0)
        or not np.all(pi >= 0.0)
        or not np.isfinite(tract_cm)
        or tract_cm <= 0
    ):
        raise ValueError("Invalid frequencies, map, weights, errors, partition prior or tract length")
    # The anchor changes when child one recombines. A prior must be
    # exchangeable within each parent so relabelling leaves it invariant.
    for i, (a, b, c, d) in enumerate(PARTITIONS):
        for v in ((b, a, c, d), (a, b, d, c)):
            if pi[i] != pi[PARTITIONS.index(_canonical(v))]:
                raise ValueError("The partition prior must be invariant to a parent's homolog labels")
    gap = np.diff(cm)
    if renewal_map is None:
        renewal_gap = gap.mean(axis=0)
    else:
        reference = np.asarray(renewal_map, dtype=float)
        if (reference.shape != (m,) or not np.isfinite(reference).all()
                or np.any(np.diff(reference) < 0)):
            raise ValueError("Parental renewal map must have one ordered cM value per marker")
        renewal_gap = np.diff(reference)
    rates = np.tile(-0.5 * np.expm1(-gap / 50.0), (n, 1))
    if phased:
        if switches is None:
            next_calls = all_calls[:, 1:, :]
            switches = 0.002 * (
                (next_calls >= 0).all(axis=2) & (next_calls[:, :, 0] != next_calls[:, :, 1])
            )
        p = np.broadcast_to(np.asarray(switches, dtype=float), (people, m - 1))
        if not np.all((p >= 0) & (p <= 0.5)):
            raise ValueError("Phase switch probabilities must lie between zero and 0.5")
        rates = np.vstack((rates, p))
    elif switches is not None:
        raise ValueError("Phase switches require phased alleles")
    block = max(1, math.isqrt(m)) if block_size is None else min(m, int(block_size))
    if block <= 0:
        raise ValueError("Expected a positive HBD checkpoint block length")
    design = _structure(n, phased, typed)
    events = (_family_indicators(design, n, phased, typed) if family_posteriors
              else (np.empty((0, 0, 0), np.uint8), np.empty((0, 0, 0), np.uint8)))
    inputs = (
        design,
        calls,
        phased,
        np.clip(freq, 1e-9, 1 - 1e-9),
        np.maximum(error, 1e-9),
        np.ascontiguousarray(w),
        np.ascontiguousarray(rates.T),
        -np.expm1(-renewal_gap / tract_cm),
        pi,
        edges,
        block,
        *events,
    )
    try:
        result = _smooth(*inputs, False)
    except FloatingPointError:
        # Preserve exact zero transition rates. A small artificial crossover
        # rate can turn a long identity tract into several false breakpoints.
        result = _smooth(*inputs, True)
    hard, post, auto, cross, moments, ancestry, phase = result
    if all(typed):
        moments[0] = np.nan
    # A missing family observation requires the usual site-specific imputation
    # fallback. It still contributes its available alleles to IBD inference.
    moments[:, (calls < 0).any(axis=1)] = np.nan
    result = HBDResult(hard, post, auto, cross, *moments)
    if not family_posteriors:
        return result
    ancestry[:, 2] *= .5
    for side, present in enumerate(typed):
        if not present:
            ancestry[:, side] = np.nan
            ancestry[:, 2:] = np.nan
            phase[:, :, 1 + side] = np.nan
    matches = ancestry[:, 4:] if phased else ancestry[:0, 4:]
    return result, FamilyPosteriors(ancestry[:, :4], matches, phase)
