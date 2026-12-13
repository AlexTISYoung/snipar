"""Joint phased inheritance-vector HMM for three or four full siblings.

A state contains each child's paternal haplotype slot plus one paternal and
one maternal inheritance partition relative to the first child. The parental
homolog labels are arbitrary at each site. All hard pair calls come from one
Viterbi path, and pair marginals integrate over all family states.
"""

import math

from numba import njit
import numpy as np

from snipar.ibd_joint import _transition


_HISTORY_LIMIT = 128 * 1024 ** 2


def joint_workspace_bytes(n_sibs, markers, posterior):
    """Conservative workspace per active family, including pair projections."""
    states = 1 << (3 * n_sibs - 2)
    full_bytes = states * markers * (2 + 8 * posterior)
    block = max(1, math.isqrt(markers))
    if full_bytes <= _HISTORY_LIMIT:
        history = full_bytes
    else:
        boundaries = (markers + block - 1) // block
        history = states * (block * (2 + 8 * posterior) + boundaries * (8 + 8 * posterior))
    pairs = n_sibs * (n_sibs - 1) // 2
    return history + states * 256 + markers * (n_sibs * 64 + pairs * (1 + 12 * posterior)) + 65536


@njit(cache=True)
def _copy_log_evidence(labels, errors, marker, partition):
    # Sum over which input homolog corresponds to inheritance group zero. A
    # singleton reported label carries no information about the partition.
    direct = reverse = .5
    for child in range(len(labels)):
        label = labels[child, marker]
        if label >= 0:
            expected = ((partition << 1) >> child) & 1
            error = errors[child, marker]
            if label == expected:
                direct *= 1. - error
                reverse *= error
            else:
                direct *= error
                reverse *= 1. - error
    if direct + reverse > 0.:
        return np.log(direct + reverse)
    direct = reverse = np.log(.5)
    for child in range(len(labels)):
        label = labels[child, marker]
        if label >= 0:
            match = label == (((partition << 1) >> child) & 1)
            e = errors[child, marker]
            direct += np.log1p(-e) if match else np.log(e)
            reverse += np.log(e) if match else np.log1p(-e)
    return np.logaddexp(direct, reverse)


@njit(cache=True)
def _homolog_log_evidence(haps, errors, marker, frequency, orient, group, homolog):
    a0, a1 = np.log1p(-frequency), np.log(frequency)
    for child in range(len(haps)):
        if (((group << 1) >> child) & 1) == homolog:
            call = haps[child, marker, (orient >> child) & 1]
            if call >= 0:
                e = errors[child, marker]
                a0 += np.log(e) if call == 1 else np.log1p(-e)
                a1 += np.log1p(-e) if call == 1 else np.log(e)
    return np.logaddexp(a0, a1)


@njit(cache=True)
def _emission(haps, marker, frequency, weight, errors, origins, copies, other,
              origin_errors, copy_errors, log_emission, emission, want_log, want_sum):
    n = len(haps)
    orientations = 1 << n
    groups = orientations // 2
    # A single parental likelihood is reusable for maternal slot complements.
    hap_log = np.empty((groups, orientations))
    log_origin = np.zeros(orientations)
    copy_log = np.empty((2, groups))
    for group in range(groups):
        copy_log[0, group] = _copy_log_evidence(copies, copy_errors, marker, group)
        copy_log[1, group] = _copy_log_evidence(other, copy_errors, marker, group)
    for orient in range(orientations):
        for child in range(len(origins)):
            origin = origins[child, marker]
            if origin >= 0:
                error = origin_errors[child, marker]
                matches = origin == ((orient >> child) & 1)
                log_origin[orient] += np.log(1. - error if matches else error)
        for group in range(groups):
            if weight == 0:
                hap_log[group, orient] = 0.
                continue
            # Integrate each founder homolog's allele once for all its carriers.
            p00 = p01 = p10 = p11 = 1.
            for child in range(n):
                call = haps[child, marker, (orient >> child) & 1]
                if call < 0:
                    continue
                error = errors[child, marker]
                p0 = error if call == 1 else 1. - error
                p1 = 1. - error if call == 1 else error
                if (group << 1) & (1 << child):
                    p10 *= p0
                    p11 *= p1
                else:
                    p00 *= p0
                    p01 *= p1
            first = (1. - frequency) * p00 + frequency * p01
            second = (1. - frequency) * p10 + frequency * p11
            # Extremely small custom errors can underflow before normalization.
            l0 = np.log(first) if first > 0 else _homolog_log_evidence(
                haps, errors, marker, frequency, orient, group, 0)
            l1 = np.log(second) if second > 0 else _homolog_log_evidence(
                haps, errors, marker, frequency, orient, group, 1)
            hap_log[group, orient] = weight * (l0 + l1)

    logs = np.empty((2, groups, orientations))
    role_max = np.empty((2, orientations))
    max_orientation = np.empty(orientations)
    for o in range(orientations):
        for role in range(2):
            source = o if role == 0 else (orientations - 1) ^ o
            peak = -np.inf
            for g in range(groups):
                value = hap_log[g, source] + copy_log[role, g]
                logs[role, g, o] = value
                peak = max(peak, value)
            role_max[role, o] = peak
        max_orientation[o] = role_max[0, o] + role_max[1, o] + log_origin[o]
    peak = max_orientation.max()
    if not np.isfinite(peak):
        return False
    if want_log:
        for father in range(groups):
            for mother in range(groups):
                start = (father * groups + mother) * orientations
                for o in range(orientations):
                    log_emission[start + o] = logs[0, father, o] + logs[1, mother, o] + log_origin[o] - peak
    if want_sum:
        # Convert O(groups*orientations) factors, avoiding an exponential per state.
        for o in range(orientations):
            scale = np.exp(max_orientation[o] - peak)
            for g in range(groups):
                if scale == 0.:
                    logs[0, g, o] = logs[1, g, o] = 0.
                else:
                    logs[0, g, o] = np.exp(logs[0, g, o] - role_max[0, o]) * scale
                    logs[1, g, o] = np.exp(logs[1, g, o] - role_max[1, o])
        for father in range(groups):
            for mother in range(groups):
                start = (father * groups + mother) * orientations
                for o in range(orientations):
                    emission[start + o] = logs[0, father, o] * logs[1, mother, o]
    return True


@njit(cache=True)
def _sum_flip(values, mask, change, log_scale):
    if change == 0:
        return
    # The highest set bit splits each XOR pair across two contiguous halves.
    stride = 1
    while stride * 2 <= mask:
        stride *= 2
    stay = 1. - change
    if log_scale:
        direct, flip = np.log(stay), np.log(change)
        for start in range(0, len(values), 2 * stride):
            for i in range(start, start + stride):
                j = i ^ mask
                a, b = values[i], values[j]
                values[i] = np.logaddexp(direct + a, flip + b)
                values[j] = np.logaddexp(direct + b, flip + a)
        return
    for start in range(0, len(values), 2 * stride):
        for i in range(start, start + stride):
            j = i ^ mask
            a, b = values[i], values[j]
            values[i] = stay * a + change * b
            values[j] = stay * b + change * a


@njit(cache=True)
def _sum_transfer(values, switches, interval, cm, n, log_scale):
    for child in range(n):
        _sum_flip(values, 1 << child, switches[child, interval], log_scale)
    groups = 1 << (n - 1)
    # Emission state index is (father * groups + mother) * 2**n + orientation.
    for side in range(2):
        shift = n if side == 1 else 2 * n - 1
        distance = cm[side, interval + 1] - cm[side, interval]
        if not distance:
            continue
        r = -.5 * np.expm1(-distance / 50.)
        for child in range(n - 1):
            _sum_flip(values, 1 << (shift + child), r, log_scale)
        # A crossover in the anchor child toggles the whole relative partition.
        _sum_flip(values, (groups - 1) << shift, r, log_scale)


@njit(cache=True)
def _max_flip(values, sources, bit, change):
    if change == 0.:
        return
    log_stay, log_change = np.log1p(-change), np.log(change)
    for start in range(0, len(values), 2 * bit):
        for i in range(start, start + bit):
            j = i + bit
            a, b = values[i], values[j]
            pa, pb = sources[i], sources[j]
            left, right = a + log_stay, b + log_change
            swap = right > left or (right == left and pb < pa)
            values[i] = right if swap else left
            sources[i] = pb if swap else pa
            left, right = b + log_stay, a + log_change
            swap = right > left or (right == left and pa < pb)
            values[j] = right if swap else left
            sources[j] = pa if swap else pb


@njit(cache=True)
def _max_partition(values, sources, output, pointers, stride, kernel):
    # Unlike sum-product, max-product must use the whole partition transition:
    # the two complementary anchor histories have already been marginalized.
    groups = len(kernel)
    for block in range(0, len(values), groups * stride):
        for dest in range(groups):
            start = block + dest * stride
            for i in range(start, start + stride):
                output[i] = values[i] + kernel[0]
                pointers[i] = sources[i]
            for change in range(1, groups):
                offset = ((dest ^ change) - dest) * stride
                cost = kernel[change]
                for i in range(start, start + stride):
                    old = i + offset
                    candidate = values[old] + cost
                    if candidate > output[i] or (candidate == output[i] and sources[old] < pointers[i]):
                        output[i] = candidate
                        pointers[i] = sources[old]


@njit(cache=True)
def _forward(haps, freqs, cm, switches, weights, errors, origins, copies, other, origin_errors, copy_errors,
             first, last, viterbi, alpha, pointers, forward, save, posterior, log_scale):
    n = len(haps)
    groups = 1 << (n - 1)
    states = len(alpha)
    distances = np.zeros(groups, dtype=np.int8)
    for i in range(1, groups):
        distances[i] = distances[i // 2] + i % 2
    kernel = np.empty(groups)
    log_kernel = np.empty(groups)
    work = np.empty(states)
    sources = np.empty(states, np.int16)
    log_emission = np.empty(states)
    emission = np.empty(states)
    for marker in range(first, last):
        if not _emission(haps, marker, freqs[marker], weights[marker], errors, origins, copies,
                         other, origin_errors, copy_errors, log_emission, emission, True, posterior and not log_scale):
            return marker
        pointer = pointers[marker - first if save else 0]
        for state in range(states):
            pointer[state] = state
        if marker > 0:
            interval = marker - 1
            paternal = cm[0, marker] - cm[0, interval]
            maternal = cm[1, marker] - cm[1, interval]
            for child in range(n):
                _max_flip(viterbi, pointer, 1 << child, switches[child, interval])
            if maternal or paternal:
                _transition(maternal, n, distances, kernel, log_kernel)
                _max_partition(viterbi, pointer, work, sources, 1 << n, log_kernel)
                if paternal != maternal:
                    _transition(paternal, n, distances, kernel, log_kernel)
                _max_partition(work, sources, viterbi, pointer, groups << n, log_kernel)
            if posterior:
                _sum_transfer(alpha, switches, interval, cm, n, log_scale)
        viterbi += log_emission
        peak = viterbi.max()
        if not np.isfinite(peak):
            return marker
        viterbi -= peak
        if posterior:
            if log_scale:
                alpha += log_emission
                alpha -= alpha.max()
            else:
                alpha *= emission
                total = alpha.sum()
                if total == 0.:
                    return marker
                alpha /= total
                # A floating-point zero can erase a viable inheritance path
                # across a long interval with no recombination or phase switches.
                if alpha.min() < 1e-290:
                    for i in range(states):
                        if alpha[i] < 1e-290 and np.isfinite(viterbi[i]):
                            return marker
            if save:
                forward[marker - first] = alpha
    return -1


@njit(cache=True, nogil=True)
def _infer(haps, pair_rows, freqs, cm, switches, weights, errors, origins, copies, other, origin_errors,
           copy_errors, hard, marginals, block_size, log_scale):
    n, markers, _ = haps.shape
    groups = 1 << (n - 1)
    orientations = 1 << n
    states = groups * groups * orientations
    blocks = (markers + block_size - 1) // block_size
    posterior = marginals.size != 0
    # Each partition-pair projection applies to all orientations.
    sharing = np.empty((len(pair_rows), groups * groups), dtype=np.int8)
    for j in range(len(pair_rows)):
        a, b = pair_rows[j]
        for p in range(groups * groups):
            father, mother = (p // groups) << 1, (p % groups) << 1
            paternal = ((father >> a) ^ (father >> b)) & 1
            maternal = ((mother >> a) ^ (mother >> b)) & 1
            sharing[j, p] = 2 - paternal - maternal
    pointers = np.empty((block_size, states), dtype=np.int16)
    forward = np.empty((block_size if posterior else 0, states))
    checkpoints = np.empty((blocks if blocks > 1 else 0, states))
    alpha_checkpoints = np.empty((blocks if blocks > 1 and posterior else 0, states))
    viterbi = np.zeros(states)
    alpha = np.full(states, 0. if log_scale else 1. / states)
    for b in range(blocks):
        if blocks > 1:
            checkpoints[b] = viterbi
            if posterior:
                alpha_checkpoints[b] = alpha
        fail = _forward(haps, freqs, cm, switches, weights, errors, origins, copies, other,
                        origin_errors, copy_errors, b * block_size, min((b + 1) * block_size, markers),
                        viterbi, alpha, pointers, forward, blocks == 1, posterior, log_scale)
        if fail >= 0:
            return fail
    state = viterbi.argmax()
    beta = np.full(states, 0. if log_scale else 1.)
    mass = np.empty(groups * groups)
    emission = np.empty(states)
    for b in range(blocks - 1, -1, -1):
        first, last = b * block_size, min((b + 1) * block_size, markers)
        if blocks > 1:
            viterbi[:] = checkpoints[b]
            if posterior:
                alpha[:] = alpha_checkpoints[b]
            _forward(haps, freqs, cm, switches, weights, errors, origins, copies, other,
                     origin_errors, copy_errors, first, last, viterbi, alpha, pointers, forward, True, posterior, log_scale)
        for marker in range(last - 1, first - 1, -1):
            local = marker - first
            for j in range(len(pair_rows)):
                hard[j, marker] = sharing[j, state // orientations]
            if posterior:
                offset = np.max(forward[local] + beta) if log_scale else 0.
                total = 0.
                for p in range(len(mass)):
                    m = 0.
                    for o in range(orientations):
                        s = p * orientations + o
                        if log_scale:
                            m += np.exp(forward[local, s] + beta[s] - offset)
                        else:
                            m += forward[local, s] * beta[s]
                    mass[p] = m
                    total += m
                if total == 0.:
                    return marker
                for j in range(len(pair_rows)):
                    projected = np.zeros(3)
                    for p in range(len(mass)):
                        projected[sharing[j, p]] += mass[p]
                    marginals[j, marker] = projected / total
                if marker:
                    _emission(haps, marker, freqs[marker], weights[marker], errors, origins, copies,
                              other, origin_errors, copy_errors, viterbi, emission, log_scale, not log_scale)
                    if log_scale:
                        beta += viterbi
                    else:
                        beta *= emission
                    _sum_transfer(beta, switches, marker - 1, cm, n, log_scale)
                    if log_scale:
                        beta -= beta.max()
                    else:
                        total = beta.sum()
                        if total == 0.:
                            return marker
                        beta /= total
                        if beta.min() < 1e-290:
                            for i in range(states):
                                if 0. < beta[i] < 1e-290:
                                    return marker
            state = pointers[local, state]
    return -1


def _probabilities(values, shape, name, *, labels=False):
    try:
        result = np.broadcast_to(np.asarray(values, dtype=float), shape)
    except ValueError as error:
        raise ValueError(f'{name} must broadcast to {shape}') from error
    valid = ((result > 0) & (result <= .5) if labels else (result >= 0) & (result <= 1))
    if not valid.all():
        raise ValueError(f'Invalid {name} probabilities')
    return result


def infer_phased_joint_family(haplotypes, pair_rows, freqs, genetic_map, switch_rates, allele_errors,
                              *, weights=None, posterior=False, parent_origin=None, parent_haplotype=None,
                              other_parent_haplotype=None, parent_origin_error=.01, parent_haplotype_error=.01):
    """Infer one family path and project it onto requested sibling pairs.

    Haplotypes have shape (3 or 4 siblings, markers, 2). Switch probabilities
    broadcast to (siblings, markers-1) and allele errors to (siblings, markers).
    Supply one cM vector or two rows of paternal and maternal cM, in
    that order. Labels use the phased pair model conventions for parental slot, paternal
    homolog and maternal homolog, respectively, with -1 for unresolved calls.
    Returned hard IBD has shape (pairs, markers). The optional posterior has
    an additional final axis for IBD0, IBD1 and IBD2.
    """
    haps = np.asarray(haplotypes)
    if haps.ndim != 3 or haps.shape[0] not in (3, 4) or haps.shape[2] != 2 or not haps.shape[1]:
        raise ValueError('Joint phased IBD requires three or four siblings and at least one marker')
    n, m, _ = haps.shape
    if haps.dtype.kind not in 'biuf' or not np.all(np.isnan(haps) | np.isin(haps, (-1, 0, 1))):
        raise ValueError('Phased alleles must be 0, 1, -1 or NaN')
    haps = np.ascontiguousarray(np.where(np.isnan(haps), -1, haps), dtype=np.int8)
    pairs = np.asarray(pair_rows)
    if (pairs.ndim != 2 or pairs.shape[1] != 2 or not len(pairs) or pairs.dtype.kind not in 'iu'
            or (pairs < 0).any() or (pairs >= n).any() or (pairs[:, 0] == pairs[:, 1]).any()):
        raise ValueError('Each IBD pair must index two distinct siblings')
    pairs = np.ascontiguousarray(pairs, dtype=np.intp)
    freqs = np.asarray(freqs, dtype=float)
    cm = np.asarray(genetic_map, dtype=float)
    weights = np.ones(m) if weights is None else np.asarray(weights, dtype=float)
    if (cm.shape not in ((m,), (2, m)) or not np.isfinite(cm).all()
            or any(x.shape != (m,) or not np.isfinite(x).all() for x in (freqs, weights))):
        raise ValueError('Joint IBD marker vectors must be finite and match the phased alleles')
    if ((freqs < 0) | (freqs > 1)).any() or (np.diff(cm) < 0).any() or (weights < 0).any():
        raise ValueError('Invalid allele frequencies, genetic map or marker weights')

    cm = np.broadcast_to(cm, (2, m))

    def labels(values):
        if values is None:
            return np.empty((0, m), dtype=np.int8)
        values = np.asarray(values)
        if values.shape != (n, m) or values.dtype.kind not in 'biu' or not np.isin(values, (-1, 0, 1)).all():
            raise ValueError('Parent labels must contain -1, 0 or 1 for each sibling and marker')
        return np.ascontiguousarray(values, dtype=np.int8)

    history_bytes = m * (1 << (3 * n - 2)) * (2 + 8 * posterior)
    block_size = m if history_bytes <= _HISTORY_LIMIT else math.isqrt(m)
    hard = np.empty((len(pairs), m), dtype=np.int8)
    marginal = np.empty((len(pairs), m, 3) if posterior else (0, 0, 3), dtype=np.float32)
    inputs = (haps, pairs, freqs, cm,
              _probabilities(switch_rates, (n, m - 1), 'switch'), weights,
              _probabilities(allele_errors, (n, m), 'allele error'),
              labels(parent_origin), labels(parent_haplotype), labels(other_parent_haplotype),
              _probabilities(parent_origin_error, (n, m), 'origin label error', labels=True),
              _probabilities(parent_haplotype_error, (n, m), 'copy label error', labels=True),
              hard, marginal, block_size)
    failed = _infer(*inputs, False)
    if posterior and failed >= 0:
        # The common path uses scaled linear probabilities. Retry in log
        # space if viable states lose floating-point support.
        failed = _infer(*inputs, True)
    if failed >= 0:
        raise ValueError(f'No joint phased IBD path through marker {failed + 1}; check error rates and frequencies')
    return hard, marginal if posterior else None
