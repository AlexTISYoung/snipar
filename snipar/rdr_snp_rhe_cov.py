"""Two-pass fitted sampling covariance from markers or saved relationship matrices.

A separate set of random columns fits projected phenotype covariance
coefficients. Independent columns evaluate tr(B_i V B_j V), where B_i
already includes the phenotype projection and common denominator correction.
Both directions of every trace use the same second scan. No participant,
marker, pedigree or fitted relation is dropped to compute these SEs.
"""
from collections import Counter
from zlib import crc32

import numpy as np
from scipy import sparse

from .rdr_snp_stream import _product, _read, phenotype_nnls
from .rdr_snp_uncertainty import fitted_inference


def checksum(value, name, x, z):
    """Detect a change of the measured features or their order across scans."""
    value = crc32(str((name, x.shape, x.dtype.str, z.dtype.str)).encode(), value)
    for block in (x, z):
        value = crc32(memoryview(np.ascontiguousarray(block)).cast("B"), value)
    return value


def _multiply(m, rhs, constant):
    """Multiply by a marker contribution, retaining rare dosage centering."""
    if constant is not None:
        d = m - np.asarray(constant, dtype=m.dtype)
        if np.count_nonzero(d) < 0.015 * d.size:
            r = sparse.csr_matrix(d)
            a = r.T @ rhs + constant[:, None] * rhs.sum(0, dtype=float)
            return r @ a + constant @ a
    return m @ (m.T @ rhs)


def _apply(source, order, v):
    """Compute an anchor or IBD action, keeping its existing storage order."""
    original = np.empty_like(v)
    original[order] = v
    if hasattr(source, "matmat"):
        return source.matmat(original)[order]
    if sparse.issparse(source) or isinstance(source, np.ndarray):
        return (source @ original)[order]
    out = np.empty_like(v)
    for i in range(0, len(order), 256):
        sl = slice(i, i + 256)
        out[sl] = _read(source, order, sl, False) @ v
    return out


class FittedTraces:
    """Accumulate independent kernel actions in scan 1. Apply them in scan 2."""

    def __init__(self, fit, probes, seed):
        if probes < 16 or seed < 0:
            raise ValueError("Use at least 16 fitted SE probes and a nonnegative seed")
        self.fit = fit
        self.n = n = fit.n
        self.exact = n <= min(probes, 1024)
        self.probes = probes
        self.seed = seed
        self.checksum = 0
        self.width = n if self.exact else probes
        # Separate streams for the covariance fit and for its trace, even
        # if a user explicitly chooses the same seed as for the point fit.
        if self.exact:
            self.r = np.eye(n)
            self.test = np.eye(n) * np.sqrt(n)
        else:
            s1, s2 = np.random.SeedSequence([seed, 109372, 2]).spawn(2)
            self.r = np.random.default_rng(s1).choice([-1.0, 1.0], (probes, n)).T
            self.test = np.random.default_rng(s2).choice([-1.0, 1.0], (fit.probes, n)).T
        self.qrhs = self.project(self.r)
        self.krhs = np.column_stack((self.r, self.project(self.test), fit.e))
        self.ksize = self.krhs.shape[1]
        self.kernels = {}
        self.scores = {}
        self.qmask = {}
        self.raw = None

    def project(self, a):
        u = self.fit.u
        return a - u @ (u.T @ a)

    def take_k(self, name, a):
        self.kernels[name] = a[:, -self.ksize :]
        return a[:, : -self.ksize]

    def take_a(self, name, a, mask=None):
        extra = a[:, -self.width :]
        if mask is not None:
            self.qmask[name] = mask
            extra = self.fit.prec @ extra
        self.scores[name] = self.project(extra)
        return a[:, : -self.width]

    def prepare(self, kernels, scores):
        """Nonnegative fit of phenotype products. Only the off-mask Gram is random."""
        f, n = self.fit, self.n
        r = self.test
        projected, known, rhs = [], [], []
        self.simple = {}
        for name, (a, ku, _, _, masked) in zip(f.kernel_names, kernels):
            if name not in self.kernels:
                self.kernels[name] = a @ self.krhs
                masked = f._masked_projection(a, ku)
                self.simple[name] = a
            actions = self.kernels[name]
            # The true covariance acts on unprojected vectors in the trace.
            # P is instead applied on both sides of each estimating equation.
            whole = self.project(actions[:, self.width : -1])
            rhs.append(f.e @ actions[:, -1])
            projected.append((whole - masked @ r) / np.sqrt(r.shape[1]))
            known.append(masked)
            self.kernels[name] = actions[:, : self.width].copy()
        self.blocks = {}
        for name, (a, _, _, _) in zip(f.score_names, scores):
            if name not in self.scores:
                self.blocks[name] = a
                self.scores[name] = self.project(a @ self.qrhs)
        self.test = self.krhs = self.qrhs = None
        m = len(projected)
        raw = np.empty((m, m))
        for i in range(m):
            for j in range(i + 1):
                raw[i, j] = raw[j, i] = _product(known[i], known[j]) + _product(projected[i], projected[j])
        self.raw = raw
        self.theta = phenotype_nnls(raw, np.asarray(rhs), f.vp, f.scales)

    def inference(self, h, qc, common, rare, replay, reweight=False):
        """Use the fitted kernels again, by marker replay or saved K/Q."""
        if self.raw is None:
            raise RuntimeError("Complete the randomized point fit before inference")
        self.replay = replay
        try:
            out = fitted_inference(
                qc,
                rare,
                common,
                h,
                self.probes,
                self.seed,
                None,
                None,
                phenotype_fit=self.theta,
                total=self.fit.ibd is not None,
                reweight=reweight,
                trace_provider=self,
            )
        finally:
            self.replay = None
        stored = self.fit.matrices is not None
        out.update(
            scans=0 if stored else 2,
            covariance_fit_probes=0 if self.exact else self.fit.probes,
            basis_check=self.exact,
            feature_replay_verified=not stored,
        )
        if stored:
            out["matrix_passes"] = 2
        return out

    def __call__(self, theta, active, probe_weights):
        """Return probe contributions to twice tr(B_i V B_j V)."""
        f = self.fit
        weights = np.zeros((len(probe_weights), len(f.score_names)))
        weights[:, active] = probe_weights
        wk = theta.copy()
        wk[: f.ngen] /= f.scales
        kernel = dict(zip(f.kernel_names, wk))
        score = dict(zip(f.score_names, weights.T))

        def weighted_sum(values, keys, coeff):
            a = np.zeros_like(self.r)
            for key, c in zip(keys, coeff):
                if c:
                    a += c * values[key]
            return a

        # Only the requested linear combinations of A_j R require V actions.
        br = np.column_stack([weighted_sum(self.scores, f.score_names, w) for w in weights])
        vr = weighted_sum(self.kernels, f.kernel_names, wk)
        self.kernels.clear()
        self.scores.clear()
        self.r = None
        # One Q action per bin suffices for every requested sum.
        pvr = self.project(vr)
        qrhs = f.prec @ pvr
        vbr = np.zeros_like(br)
        bvr = np.zeros((len(weights), self.n, self.width))

        def add_a(name, a):
            for j, factor in enumerate(score[name]):
                if factor:
                    bvr[j] += factor * a

        for name, a in self.simple.items():
            if kernel[name]:
                vbr += kernel[name] * (a @ br)
        for name, a in self.blocks.items():
            add_a(name, a @ pvr)
        if f.ibd is not None:
            kin, anchor = f.ibd
            if kernel["residual_ibd"]:
                vbr += kernel["residual_ibd"] * _apply(kin, f.sort, br)
            add_a("ibd_anchor", _apply(anchor, f.sort, pvr))

        checked, counts = 0, Counter()
        # Subtract the exact excluded blocks once per normalized kernel.
        # Combine the Q actions linearly before the final projection.
        mask = self.qmask
        for name, a in mask.items():
            add_a(name, -(f.prec @ (a @ qrhs)))

        def consume(name, x, z, major=None):
            nonlocal checked
            if name not in f.count:
                raise ValueError("Marker bin changed between scans")
            counts[name] += len(x)
            checked = checksum(checked, name, x, z)
            factor = kernel["snp:" + name] / f.count[name]
            if factor:
                g = np.asarray(x).T[f.sort].astype(f.dtype, copy=False)
                vbr[:] += factor * _multiply(g, br, major)
            m = np.asarray(z).T[f.sort].astype(f.dtype, copy=False)
            q = _multiply(m, qrhs, np.zeros(m.shape[1]))
            add_a("between:" + name, (f.prec @ q) / f.count[name])

        if f.matrices is None:
            self.replay(consume)
            if checked != self.checksum or counts != f.count:
                raise ValueError("Marker features changed between scans. Use identical inputs and marker order")
        else:
            # The fitted covariance determines new right sides. The same
            # read-only kernels supply these actions with the mask above.
            for name, (kin, segregation) in f.matrices.bins.items():
                factor = kernel["snp:" + name]
                if factor:
                    vbr += factor * f.matrices.apply(kin, br)
                add_a("between:" + name, f.prec @ f.matrices.apply(segregation, qrhs))
        for j in range(len(weights)):
            bvr[j] = self.project(bvr[j])
        return 2 * np.einsum(
            "aip,bip->abp", vbr.reshape(self.n, len(weights), self.width).swapaxes(0, 1), bvr
        )
