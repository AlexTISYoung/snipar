"""Family IBD/HBD inference on bounded genotype blocks and versioned posterior output."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np

from snipar import ibd_screen
from snipar.ibd_semantics import ANCESTRAL, PARENTAL
from snipar.ibd_hbd import infer_hbd_family, partition_prior, workspace_bytes
from snipar.resources import plan_batches
from snipar.utilities import encode_str_array


def add_options(parser):
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--auto-hbd", dest="hbd", action="store_const", const="auto",
        help="Select the sibling caller automatically for each family and chromosome. "
        "Check phased pairs for runs of homozygosity and unexpected sharing. "
        "Use the full HBD model for unphased data, larger sibships and unsupported scaffolds.",
    )
    mode.add_argument(
        "--hbd",
        action="store_true",
        help="Model autozygosity jointly with sibling sharing. Fit complete sets of 2–4 siblings "
        "jointly and use pairwise fits in larger families. Enables HBD-aware imputation.",
    )
    parser.add_argument(
        "--family-posteriors", action="store_true",
        help="With --hbd, save parental IBD and, for phased input, parent-of-origin and "
             "transmitted haplotype probabilities from the joint fit in the posterior HDF5. "
             "Requires at least one typed parent for a family to contribute. Implies --posterior.",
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
    family = getattr(args, "family_posteriors", False)
    if family and getattr(args, "hbd", False) is not True:
        raise ValueError("--family-posteriors requires --hbd to fit every family without screening")
    if not getattr(args, "hbd", False):
        if prior is not None or tract is not None:
            raise ValueError("HBD parameters require --hbd")
        return None
    if tract is not None and (not np.isfinite(tract) or tract <= 0.0):
        raise ValueError("--hbd-tract-cm must be positive and finite")
    result = dict(prior=partition_prior(*(prior or ())), tract_cm=tract or 12.5)
    if family:
        result["family_posteriors"] = True
    if args.hbd == 'auto':
        result['adaptive'] = True
    return result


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
    reason: object = None
    typed: object = None

    def _write_typed(self, group, m, layout):
        """One row per typed family fit, with its own IDs, independent of imputation."""
        if "typed" not in group:
            g = group.create_group("typed")
            g.attrs.update(version=1, phased=self.model.phased,
                           definition="Families with a typed parent. Missing parents and unused sibling slots are NaN.")
            g.create_dataset("ids", (0, 6), maxshape=(None, 6), dtype=self.model.name_dtype).attrs[
                "columns"
            ] = "sib1 sib2 sib3 sib4 father mother"

            def create(key, shape, columns, definition):
                g.create_dataset(
                    key, (0, m, *shape), maxshape=(None, m, *shape), dtype="f4",
                    fillvalue=np.nan, chunks=(1, min(m, 1024), *shape), **layout,
                ).attrs.update(columns=columns, definition=definition)

            create("parents", (4,), "F_father F_mother R P_any",
                   "Parental HBD probabilities, half the expected cross-parent match count, "
                   "and probability of any cross-parent match.")
            if self.model.phased:
                create("matches", (4,), "p00 p01 p10 p11",
                       "Pr(father haplotype i and mother haplotype j are IBD), zero-based input order.")
                create("phase", (4, 3), "paternal_first father_first mother_first",
                       "Per sibling in ids order. Pr(first haplotype is paternal), "
                       "Pr(father transmitted his first haplotype), Pr(mother transmitted her first haplotype).")
        g = group["typed"]
        rows = [v for v in self.typed if v is not None]
        if not rows:
            return
        start = len(g["ids"])
        for d in g.values():
            d.resize(start + len(rows), axis=0)
        g["ids"][start:] = encode_str_array([row[0] for row in rows])
        for i, (_, post) in enumerate(rows, start):
            g["parents"][i] = post.parents
            if self.model.phased:
                g["matches"][i] = post.matches
                g["phase"][i, :, :post.phase.shape[1], :] = post.phase

    def write(self, output, start):
        n, m, _ = self.sharing.shape
        layout = dict(compression="lzf", shuffle=True)
        chunk = (1, min(m, 1024))
        if "hbd" not in output:
            g = output.create_group("hbd")
            g.attrs.update(version=1, phased=self.model.phased, **self.model.options)
            if self.reason is not None:
                g.attrs["automatic"] = True
                g.create_dataset("selection", (0,), maxshape=(None,), dtype="u1").attrs["codes"] = (
                    " ".join(ibd_screen.REASONS)
                )
            g["alleles"] = encode_str_array(self.model.alleles)
            if self.model.external_freq:
                g["reference_frequency"] = self.model.freqs
            g.create_dataset(
                "sharing", (0, m, 3), maxshape=(None, m, 3), dtype="f4", chunks=(*chunk, 3), **layout
            ).attrs.update(
                columns="F1 F2 R", quantity=ANCESTRAL,
                definition="F1 and F2 are autozygosity probabilities. R is half the expected number "
                           "of ancestral matches across all four copy pairs.",
            )
            g.create_dataset("families", (0, 6), maxshape=(None, 6), dtype=self.model.name_dtype).attrs[
                "columns"
            ] = "sib1 sib2 sib3 sib4 father mother"
            g.create_dataset("calls", (0, m), maxshape=(None, m), dtype="u4", chunks=chunk, **layout)
            g.create_dataset(
                "parental", (0, m, 3), maxshape=(None, m, 3), dtype="f4", chunks=(*chunk, 3), **layout
            ).attrs.update(
                columns="intercept unobserved observed", quantity=PARENTAL,
                definition="Dosage = intercept + unobserved * allele frequency. Observed counts "
                           "distinct physical parental homologs represented, including typed parents.",
            )
        g = output["hbd"]
        if self.typed is not None:
            self._write_typed(g, m, layout)
        if self.reason is not None:
            g["selection"].resize(start + n, axis=0)
            g["selection"][start : start + n] = self.reason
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
        parental_maps,
        options,
        save,
        external_freq=False,
        ordinary=None,
    ):
        self.genotypes, self.layout = genotypes, layout
        self.markers, self.freqs = markers, freqs
        self.external_freq = external_freq
        # LD estimated in small sibships can be below one. Never let a
        # single marker count as multiple independent observations.
        self.common, self.weights, self.errors = common, np.minimum(weights, 1.0), errors / 2
        if np.any(weights > 1.0):
            print(f"Capped {np.sum(weights > 1.)} inverse LD weights at 1 for the HBD model.")
        self.phased, self.switch_rate = phased, switch_rate
        self.meiosis_map = common if parental_maps is None else parental_maps
        self.ids, self.alleles, self.options, self.save = ids, alleles, dict(options), save
        self.adaptive = self.options.pop("adaptive", False)
        self.family_posteriors = self.options.pop("family_posteriors", False)
        if self.family_posteriors and (self.adaptive or not save):
            raise ValueError("Family posterior output needs the full HBD model and a posterior file")
        self.n_typed = 0
        self.ordinary = ordinary
        if self.adaptive:
            self.default_reason = (ibd_screen.UNPHASED if not phased else
                                   ibd_screen.SCAFFOLD if ordinary is None else ibd_screen.SIBSHIP)
            degree = np.bincount(pairs.ravel(), minlength=len(ids))
            self.simple = degree == 1
            # Even a partial batch may be part of a larger sibship.
            excluded = self.options.pop("screen_excluded", None)
            if excluded is not None:
                self.simple[np.isin(ids, excluded)] = False
            self.reasons = np.zeros(len(ibd_screen.REASONS), dtype=np.int64)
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
        worker_bytes = max(workspace_bytes(n, m, phased, n_parents, self.family_posteriors)
                           for n, n_parents in sizes)
        # At most eight parental columns and four groups of three phase
        # probabilities per marker, even if a sibship spans two batches.
        per_pair = ((48 if save else 28) + 80 * self.family_posteriors) * m + 256
        workers, _ = plan_batches(
            len(pairs), per_pair, workers=threads, fixed_bytes_per_worker=worker_bytes
        )
        cap = max(1, min(4096, (64 * 1024**2) // per_pair))
        _, self.batch_size = plan_batches(
            len(pairs), per_pair, batch_size=cap, fixed_bytes=workers * worker_bytes
        )
        if ordinary is not None:
            # The models use the same workspace in sequence. Reserve space
            # for copying the preliminary paths and marginals for screening.
            self.batch_size = min(self.batch_size, max(1, ordinary.batch_size // 2))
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
        m = len(self.markers)
        paths = np.empty((len(pairs), m), dtype=np.int8)
        post = np.empty((len(pairs), m, 3), dtype=np.float32)
        # Run the ordinary model only for isolated pairs. Preserve joint
        # inference for every edge of a larger or incomplete sibship.
        reasons = None
        if self.adaptive:
            reasons = np.full(len(pairs), self.default_reason, dtype=np.uint8)
            if self.ordinary is not None:
                candidates = np.flatnonzero(self.simple[pairs].all(axis=1))
                if len(candidates):
                    initial, marginal = self.ordinary(pairs[candidates])
                    paths[candidates] = initial
                    post[candidates] = marginal
                    del initial, marginal
        detail = Batch(np.empty_like(post), [None] * len(tasks), self, reasons)
        if self.family_posteriors:
            detail.typed = [None] * len(tasks)

        def infer(index):
            rows, members = tasks[index]
            edges = np.searchsorted(members, pairs[rows])
            role = self._parents(members)
            typed = np.asarray([p for p in role if p >= 0], dtype=np.intp)
            all_rows = np.concatenate((members, typed))
            switches = None
            if self.phased:
                gt = _unpack(self.genotypes, all_rows, self.markers, -1)
                if self.ordinary is not None and len(members) == 2 and self.simple[members].all():
                    row = rows[0]
                    reasons[row] = ibd_screen.choose(self.common, paths[row], gt)
                    if reasons[row] == ibd_screen.ORDINARY:
                        # With four distinct parental lineages the relationship
                        # is half the expected number of shared homologs.
                        detail.sharing[row, :, :2] = 0.
                        detail.sharing[row, :, 2] = .5 * post[row, :, 1] + post[row, :, 2]
                        return
                nxt = gt[:, 1:]
                switches = self.switch_rate * ((nxt >= 0).all(axis=2) & (nxt[:, :, 0] != nxt[:, :, 1]))
            else:
                gt = _family_calls(self.genotypes, all_rows, self.markers, self.layout)
            n = len(members)
            parent = iter(gt[n:])
            father, mother = (next(parent) if p >= 0 else None for p in role)
            # A joint fit can be repeated over several internal batches.
            # Export it only in the batch containing its first sibling edge.
            write = self.save and np.any(np.all(np.sort(edges, axis=1) == [0, 1], axis=1))
            export = self.family_posteriors and write and len(typed) > 0
            result = infer_hbd_family(
                gt[:n],
                edges,
                self.freqs,
                self.meiosis_map,
                father=father,
                mother=mother,
                allele_error=self.errors,
                weights=self.weights,
                switches=switches,
                # Older ancestral tracts are not formed by the focal parents' meioses.
                renewal_map=self.common,
                family_posteriors=export,
                **self.options,
            )
            if write:
                people = (
                    list(self.ids[members])
                    + [""] * (4 - n)
                    + [self.ids[p] if p >= 0 else "" for p in role]
                )
            if export:
                result, parental = result
                detail.typed[index] = (people, parental)
            paths[rows] = result.hard_ibd
            post[rows] = result.ibd_posterior
            for j in (0, 1):
                detail.sharing[rows, :, j] = result.autozygosity[edges[:, j]]
            detail.sharing[rows, :, 2] = result.relatedness
            if write and len(typed) < 2:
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
        if self.adaptive:
            self.reasons += np.bincount(reasons, minlength=len(ibd_screen.REASONS))
        if self.family_posteriors:
            self.n_typed += sum(row is not None for row in detail.typed)
        return paths, post, detail

    def report(self):
        if self.family_posteriors:
            if not self.n_typed:
                print("WARNING: No sibling fits had a genotyped parent. hbd/typed is empty.")
            else:
                print(f"Saved {self.n_typed:,} family fits in hbd/typed. "
                      + ("Haplotype order follows the phased input." if self.phased
                         else "Unphased data provide parental sharing only."))
        if self.adaptive:
            summary = dict(zip(ibd_screen.REASONS, self.reasons))
            print("Automatic sibling IBD selection (pairs): " +
                  ", ".join(f"{name}={count:,}" for name, count in summary.items() if count))
