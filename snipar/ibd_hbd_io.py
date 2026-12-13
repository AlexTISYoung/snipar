"""Family IBD/HBD inference on bounded genotype blocks and versioned posterior output."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from itertools import chain

import numpy as np

from snipar.ibd_hbd import infer_hbd_family, partition_prior, workspace_bytes
from snipar.resources import plan_batches
from snipar.utilities import encode_str_array


def add_options(parser):
    parser.add_argument(
        "--hbd",
        action="store_true",
        help="Model autozygosity jointly with sibling sharing. Fit complete sets of 2–4 siblings "
        "jointly and use pairwise fits in larger families. Enables HBD-aware imputation.",
    )
    parser.add_argument(
        "--hbd-tract-cm",
        type=float,
        help="Mean interval between parental identity renewals in cM (default 12.5).",
    )
    parser.add_argument(
        "--hbd-prior",
        nargs=3,
        type=float,
        metavar=("CROSS", "WITHIN", "MULTIPLE"),
        help="Prior masses for a cross-parent match, one within-parent match, and multiple "
        "matches (default 0.03 0.009 0.001).",
    )


def options(args):
    prior = getattr(args, "hbd_prior", None)
    tract = getattr(args, "hbd_tract_cm", None)
    if not getattr(args, "hbd", False):
        if prior is not None or tract is not None:
            raise ValueError("HBD parameters require --hbd")
        return None
    if tract is not None and (not np.isfinite(tract) or tract <= 0.0):
        raise ValueError("--hbd-tract-cm must be positive and finite")
    return dict(prior=partition_prior(*(prior or ())), tract_cm=tract or 12.5)


def call_codes(calls):
    """Four bits per person, in the exact allele and haplotype order used to fit."""
    packed = np.zeros(calls.shape[1], dtype=np.uint32)
    for i, obs in enumerate(calls):
        if obs.ndim == 2:
            v = np.where(obs[:, 0] < 0, 2, obs[:, 0]) + 4 * np.where(obs[:, 1] < 0, 2, obs[:, 1])
        else:
            v = np.where(obs < 0, 3, obs)
        packed |= v.astype(np.uint32) << (4 * i)
    return packed


def marker_alleles(source, markers):
    if source.bed:
        return np.column_stack((source.reader.allele_1[markers], source.reader.allele_2[markers]))
    return np.asarray([s.split(",") for s in np.asarray(source.reader.allele_ids)[markers]])


@dataclass
class Batch:
    # Per dyad [F1, F2, R] and one parental posterior per distinct family.
    sharing: np.ndarray
    families: list
    model: object

    def write(self, output, start):
        n, m, _ = self.sharing.shape
        layout = dict(compression="lzf", shuffle=True)
        chunk = (1, min(m, 1024))
        if "hbd" not in output:
            g = output.create_group("hbd")
            g.attrs.update(version=1, phased=self.model.phased, **self.model.options)
            g["alleles"] = encode_str_array(self.model.alleles)
            if self.model.external_freq:
                g["reference_frequency"] = self.model.freqs
            g.create_dataset(
                "sharing", (0, m, 3), maxshape=(None, m, 3), dtype="f4", chunks=(*chunk, 3), **layout
            ).attrs["columns"] = "F1 F2 R"
            g.create_dataset("families", (0, 6), maxshape=(None, 6), dtype=self.model.name_dtype).attrs[
                "columns"
            ] = "sib1 sib2 sib3 sib4 father mother"
            g.create_dataset("calls", (0, m), maxshape=(None, m), dtype="u4", chunks=chunk, **layout)
            g.create_dataset(
                "parental", (0, m, 3), maxshape=(None, m, 3), dtype="f4", chunks=(*chunk, 3), **layout
            ).attrs["columns"] = "intercept unobserved observed"
        g = output["hbd"]
        g["sharing"].resize(start + n, axis=0)
        g["sharing"][start : start + n] = self.sharing
        rows = [row for row in self.families if row is not None]
        if rows:
            first = len(g["families"])
            for name in ("families", "calls", "parental"):
                g[name].resize(first + len(rows), axis=0)
            g["families"][first:] = encode_str_array([row[0] for row in rows])
            for i, (_, calls, posterior) in enumerate(rows, first):
                g["calls"][i] = calls
                g["parental"][i] = posterior


class FamilyHBDInference:
    """Fit a single state model per family, including both typed parents if available."""

    def __init__(
        self,
        stack,
        genotypes,
        layout,
        markers,
        freqs,
        common,
        weights,
        errors,
        switch_rate,
        pairs,
        groups,
        threads,
        *,
        ids,
        alleles,
        phased,
        duos,
        roles,
        ancestry,
        options,
        save,
        external_freq=False,
    ):
        self.genotypes, self.layout = genotypes, layout
        self.markers, self.freqs = markers, freqs
        self.external_freq = external_freq
        # LD estimated in small sibships can be below one. Never let a
        # single marker count as multiple independent observations.
        self.common, self.weights, self.errors = common, np.minimum(weights, 1.0), errors / 2
        if np.any(weights > 1.0):
            print(f"Capped {np.sum(weights > 1.)} inverse LD weights at 1 for the HBD model.")
        self.phased, self.switch_rate, self.grid = phased, switch_rate, ancestry
        self.ids, self.alleles, self.options, self.save = ids, alleles, options, save
        self.name_dtype = encode_str_array(ids).dtype
        self.parents = {}
        for (parent, child), side in zip(duos, roles):
            self.parents.setdefault(child, [-1, -1])[side] = parent
        m = len(markers)
        sizes = {(2, 0)}
        if len(duos):
            sizes.update((2, sum(p >= 0 for p in parents)) for parents in self.parents.values())
        for members in groups:
            sizes.add((len(members), sum(p >= 0 for p in self._parents(members))))
        worker_bytes = max(workspace_bytes(n, m, phased, n_parents) for n, n_parents in sizes)
        per_pair = (48 if save else 28) * m + 256
        workers, _ = plan_batches(
            len(pairs), per_pair, workers=threads, fixed_bytes_per_worker=worker_bytes
        )
        cap = max(1, min(4096, (64 * 1024**2) // per_pair))
        _, self.batch_size = plan_batches(
            len(pairs), per_pair, batch_size=cap, fixed_bytes=workers * worker_bytes
        )
        self.executor = (
            stack.enter_context(ThreadPoolExecutor(max_workers=workers)) if workers > 1 else None
        )
        print(
            f"Joint sibling IBD and HBD with {workers} worker(s). "
            f"Physical transmissions and ancestral sharing are reported separately."
        )

    def _parents(self, members):
        viewed = {tuple(self.parents.get(i, (-1, -1))) for i in members}
        if len(viewed) != 1:
            raise ValueError("Inconsistent typed parents within a full sibship")
        return next(iter(viewed))

    def __call__(self, pairs, labels, groups):
        from snipar.ibd import _family_calls
        from snipar.ibd_prephase import _unpack

        tasks = []
        pending = {}
        for i, (a, b) in enumerate(pairs):
            if labels is not None and labels[i] >= 0:
                pending.setdefault(labels[i], []).append(i)
            else:
                tasks.append((np.array([i]), np.sort([a, b])))
        tasks.extend((np.asarray(loc), groups[group]) for group, loc in pending.items())
        if self.grid is not None:
            self.grid.prepare(chain.from_iterable(self.grid.parents(members) for _, members in tasks))
        m = len(self.markers)
        paths = np.empty((len(pairs), m), dtype=np.int8)
        post = np.empty((len(pairs), m, 3), dtype=np.float32)
        detail = Batch(np.empty_like(post), [None] * len(tasks), self)

        def infer(index):
            rows, members = tasks[index]
            edges = np.searchsorted(members, pairs[rows])
            role = self._parents(members)
            typed = np.asarray([p for p in role if p >= 0], dtype=np.intp)
            all_rows = np.concatenate((members, typed))
            cm = self.common
            if self.grid is not None:
                cm = [self.grid.coordinates(k) for k in self.grid.parents(members)]
            switches = None
            if self.phased:
                gt = _unpack(self.genotypes, all_rows, self.markers, -1)
                nxt = gt[:, 1:]
                switches = self.switch_rate * ((nxt >= 0).all(axis=2) & (nxt[:, :, 0] != nxt[:, :, 1]))
            else:
                gt = _family_calls(self.genotypes, all_rows, self.markers, self.layout)
            n = len(members)
            parent = iter(gt[n:])
            father, mother = (next(parent) if p >= 0 else None for p in role)
            result = infer_hbd_family(
                gt[:n],
                edges,
                self.freqs,
                cm,
                father=father,
                mother=mother,
                allele_error=self.errors,
                weights=self.weights,
                switches=switches,
                **self.options,
            )
            paths[rows] = result.hard_ibd
            post[rows] = result.ibd_posterior
            for j in (0, 1):
                detail.sharing[rows, :, j] = result.autozygosity[edges[:, j]]
            detail.sharing[rows, :, 2] = result.relatedness
            # A family can straddle pair batches. Emit once at its first two
            # members, even if a different dyad was listed first.
            if self.save and len(typed) < 2 and np.any(np.all(np.sort(edges, axis=1) == [0, 1], axis=1)):
                people = (
                    list(self.ids[members])
                    + [""] * (4 - n)
                    + [self.ids[p] if p >= 0 else "" for p in role]
                )
                # Keep the coefficient of an unobserved ancestral allele
                # separate for the imputation run's PC-adjusted frequency.
                intercept = result.dosage - result.unobserved * self.freqs
                moments = np.column_stack((intercept, result.unobserved, result.observed)).astype(
                    np.float32
                )
                detail.families[index] = (people, call_codes(gt), moments)

        for _ in (
            self.executor.map(infer, range(len(tasks)))
            if self.executor
            else map(infer, range(len(tasks)))
        ):
            pass
        return paths, post, detail
