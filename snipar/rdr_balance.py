"""Phenotype-free checks of parental and directed offspring–parent sharing.

For a complete-parent pair set B = K(Mi,Mj), U = K(Gi,Mj), V = K(Mi,Gj).
M is the parental midpoint. In RDR units R_par=2B and R_o,par=U+V.
This module retains Q!=0 when R=0. The directed checks are separate.

The standard deviations concern an ideal Mendelian complement randomization,
conditional on the parental chromosomes. The randomization holds genotyping
and IBD callability fixed. It assumes one independently flippable sign per
family and is a diagnostic, not a heritability SE or a formal test of all
sources of bias. Haplotype-dependent filters, inference error and pedigrees
containing multiple generations of offspring merit further investigation.
"""
import argparse
import csv
from hashlib import blake2b
from pathlib import Path
import sqlite3

import numpy as np
from scipy import sparse


def _rank(s, seed):
    payload = f"{seed}:{s}".encode("utf8")
    return blake2b(payload, digest_size=16).digest()


class ComplementMoments:
    """Accumulate family pairs, using all products for each dyad together.

    After flipping each family's homolog labels, Q'=s_a s_b Q and
    R'=B+s_a(U-B)+s_b(V-B)+s_a s_b Q_full. At distinct unordered
    family pairs the products s_a s_b are orthogonal. Terms with a
    single sign for the same family must be summed before squaring.
    """

    def __init__(self, nfamilies):
        self.first = np.zeros(nfamilies)
        self.second = np.zeros(nfamilies)
        self.totals = np.zeros(9)
        self.count = self.zero = self.groups = 0
        self.variance = np.zeros(2)

    def update(self, f, g, q, r, b, u, v, *, unique=False):
        """Accept arrays with each family pair in exactly one update.

        A pair may have multiple rows in an update. Pass unique=True
        only for one focal child per family. The caller fixes the order
        of families before inspecting sharing.
        """
        f, g = np.asarray(f, int), np.asarray(g, int)
        q, r, b, u, v = (np.asarray(x, float) for x in (q, r, b, u, v))
        if q.ndim != 1 or any(x.shape != q.shape for x in (f, g, r, b, u, v)):
            raise ValueError("Expected one vector per pair statistic")
        if any(not np.isfinite(x).all() for x in (q, r, b, u, v)):
            raise ValueError("Nonfinite sharing in calibration")
        n = len(self.first)
        if np.any((f == g) | (f < 0) | (g < 0) | (f >= n) | (g >= n)):
            raise ValueError("Expected distinct nuclear families with valid indices")
        use = np.abs(q) > 1.0e-14
        if not use.any():
            return
        f, g, q, r, b, u, v = (x[use] for x in (f, g, q, r, b, u, v))
        zero = r == 0.0
        self.count += len(q)
        self.zero += int(zero.sum())
        qb = q * b
        self.totals += [
            q @ q,
            q @ r,
            qb.sum(),
            q @ u,
            q @ v,
            q @ (r - u - v + b),
            q.sum(),
            q[~zero].sum(),
            q[zero] @ q[zero],
        ]
        np.add.at(self.first, g, q * (u - b))
        np.add.at(self.second, f, q * (v - b))
        if not unique:
            _, inv = np.unique(np.minimum(f, g) * n + np.maximum(f, g), return_inverse=True)
            q = np.bincount(inv, weights=q)
            qb = np.bincount(inv, weights=qb)
        self.groups += len(q)
        self.variance += [q @ q, qb @ qb]

    def summary(self):
        d, qr, qb, qu, qv, qfull, q, positive_q, zero_d = self.totals
        if not np.isclose(qr - qfull, qu + qv - qb, atol=1.0e-9, rtol=1.0e-7):
            raise ArithmeticError("Directed response decomposition failed")
        vq, vb = self.variance
        a, b = self.first, self.second

        def divide(x, y=d):
            return float(x / y) if y > 0.0 else None

        out = dict(
            informative_pairs=int(self.count),
            family_pairs=int(self.groups),
            zero_child_pairs=int(self.zero),
            sum_q2=float(d),
            sum_qr=float(qr),
            zero_child_fraction=divide(zero_d),
            child_response=divide(qr),
            full_response=divide(qfull),
            signed_sum=float(q),
            signed_sum_positive_only=float(positive_q),
        )
        for name, num, var in [
            ("signed", q, vq),
            ("parent", qb, vb),
            ("child1_parent2", qu, vb + a @ a),
            ("child2_parent1", qv, vb + b @ b),
            ("child_parent_sum", qu + qv, 4 * vb + (a + b) @ (a + b)),
            ("response_difference", qr - qfull, vb + (a + b) @ (a + b)),
        ]:
            sd = np.sqrt(var)
            out[name + "_ratio"] = divide(num)
            out[name + "_sign_sd"] = divide(sd)
            out[name + "_standardized"] = divide(num, sd) if sd > 1.0e-14 else None
        return out


def _analysis_rows(con, seed, maximum):
    rows = con.execute(
        """SELECT p.family,p.id,t.person,t.k,t.p,t.m
                         FROM trio_offspring t JOIN people p USING(person)
                         ORDER BY p.family,p.id"""
    )
    homes = {}
    for family, name, person, child, father, mother in rows:
        homes.setdefault(family, []).append((name, person, child, father, mother))
    order = sorted(homes, key=lambda f: (_rank(f, seed), f))
    if maximum:
        order = order[:maximum]
    groups = []
    for family in order:
        kids = sorted(homes[family], key=lambda x: (_rank(x[0], seed + 1), x[0]))
        if len({(x[3], x[4]) for x in kids}) != 1:
            raise ValueError("A nuclear family has inconsistent parental indices")
        groups.append(kids)
    if len(groups) < 2:
        raise ValueError("Balance checks require at least two complete-parent families")
    return groups


def _matrices(con, homes, original=False):
    """Read a bounded, prespecified set of families. Never read phenotypes."""
    n = len(homes)
    members = sorted({v for group in homes for kid in group for v in kid[2:]})
    index = {m: i for i, m in enumerate(members)}
    kin = np.zeros((len(members), len(members)))
    cursor = con.execute("SELECT i,j,r FROM trio_kin")
    for rows in iter(lambda: cursor.fetchmany(65536), []):
        i, j, value = np.asarray(rows).T
        lhs = np.fromiter((index.get(x, -1) for x in i.astype(int)), int, count=len(i))
        rhs = np.fromiter((index.get(x, -1) for x in j.astype(int)), int, count=len(i))
        ok = (lhs >= 0) & (rhs >= 0)
        kin[lhs[ok], rhs[ok]] = kin[rhs[ok], lhs[ok]] = value[ok]
    if original:
        for i, j, value in con.execute("SELECT i,j,r FROM trio_segment_overrides"):
            if i in index and j in index:
                a, b = index[i], index[j]
                kin[a, b] = kin[b, a] = value
    # No diagonal is used, since families with a member in common are excluded.
    focal = np.array([index[g[0][2]] for g in homes])
    par = np.array([[index[x] for x in g[0][3:]] for g in homes])
    r = kin[np.ix_(focal, focal)]
    u = (kin[np.ix_(focal, par[:, 0])] + kin[np.ix_(focal, par[:, 1])]) * 0.5
    b = sum(kin[np.ix_(par[:, i], par[:, j])] for i in (0, 1) for j in (0, 1)) * 0.25
    sizes = np.array([len(g) for g in homes])
    q = np.array([index[x[2]] for g in homes for x in g])
    avg = sparse.csr_matrix(
        (np.repeat(1.0 / sizes, sizes), (np.repeat(np.arange(n), sizes), q)), shape=(n, len(members))
    )
    sibling = sparse.csr_matrix((np.ones(n), (np.arange(n), focal)), shape=avg.shape) - avg
    other = sparse.csr_matrix((np.ones(n), (np.arange(n), focal)), shape=avg.shape)
    other = other - sparse.csr_matrix(
        (np.full(n * 2, 0.5), (np.repeat(np.arange(n), 2), par.ravel())), shape=avg.shape
    )
    # Use the same diploid calls to form both parental and offspring matrices.
    # Unobserved parental copies do not enter the sibling-only score.
    temp = sibling @ kin
    ss = (sibling @ temp.T).T
    st = (other @ temp.T).T
    return sizes, r, b, u, ss, st


def _exclusions(con, homes):
    n = len(homes)
    skip = np.zeros((n, n), bool)
    index = {}
    overlap = {}
    for f, group in enumerate(homes):
        for x in group:
            index[x[1]] = f
            for v in x[2:]:
                overlap.setdefault(v, set()).add(f)
    for same in overlap.values():
        if len(same) > 1:
            a = list(same)
            skip[np.ix_(a, a)] = True
    for i, j in con.execute("SELECT i,j FROM trio_lineage"):
        if i in index and j in index:
            f, g = index[i], index[j]
            skip[f, g] = skip[g, f] = True
    return skip


def cache_checks(con, *, seed=4021, max_families=1500, source="auto", stratify=False):
    """One focal child per complete-parent family, selected independently of IBD.

    Three comparisons use the same families with >=2 genotyped offspring.
    Family order and the index child within each are assigned by stable hashes.
    """
    if max_families < 0:
        raise ValueError("The family limit must be nonnegative")
    homes = _analysis_rows(con, seed, max_families)
    n = len(homes)
    skip = _exclusions(con, homes)
    has_raw = (
        con.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' " "AND name='trio_segment_overrides'"
        ).fetchone()
        is not None
    )
    if source not in ("auto", "segments", "trio"):
        raise ValueError("Expected auto, segments or trio as the source")
    if source == "segments" and not has_raw:
        raise ValueError("Rebuild design to recover the original parental segment calls")
    original = has_raw and source != "trio"
    label = "segments" if original else ("trio" if source == "trio" else "trio_legacy")
    sizes, r, b, u, ss, st = _matrices(con, homes, original)
    rows = {}
    comparisons = ["trios", "matched_trios", "siblings_trio", "siblings"]
    if stratify:
        comparisons.extend(["both_single", "one_single"])
    for name in comparisons:
        bank = ComplementMoments(n)
        eligible = 0
        for start in range(0, n, 64):
            i, j = np.nonzero(~skip[start : start + 64])
            i += start
            keep = i < j
            if name == "both_single":
                keep &= (sizes[i] == 1) & (sizes[j] == 1)
            elif name == "one_single":
                keep &= (sizes[i] == 1) ^ (sizes[j] == 1)
            elif name != "trios":
                keep &= (sizes[i] >= 2) & (sizes[j] >= 2)
            i, j = i[keep], j[keep]
            eligible += len(i)
            rr, bb, uu, vv = r[i, j], b[i, j], u[i, j], u[j, i]
            q = (
                ss[i, j]
                if name == "siblings"
                else st[i, j]
                if name == "siblings_trio"
                else rr - uu - vv + bb
            )
            bank.update(i, j, q, rr, bb, uu, vv, unique=True)
        count = (
            n
            if name in ("trios", "one_single")
            else int(sum(sizes == 1 if name == "both_single" else sizes >= 2))
        )
        rows[name] = dict(source=label, families=count, eligible_pairs=eligible, **bank.summary())
    return rows


def run(design, *, seed=4021, max_families=1500, source="auto", stratify=False):
    """Open the completed snipar-rdr design read-only."""
    uri = Path(design).resolve().as_uri() + "?mode=ro"
    try:
        with sqlite3.connect(uri, uri=True) as con:
            return cache_checks(con, seed=seed, max_families=max_families, source=source, stratify=stratify)
    except sqlite3.OperationalError as e:
        raise ValueError("Provide a readable design cache with complete-parent relationships") from e


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="snipar-rdr balance",
        description="Check signed IBD against both parents using held-out trios. "
        "Uses one hash-selected child per family and no phenotypes.",
    )
    parser.add_argument("--design", type=Path, required=True, help="existing snipar-rdr design SQLite file")
    parser.add_argument("--seed", type=int, default=4021)
    parser.add_argument(
        "--max-families",
        type=int,
        default=1500,
        help="hash-sample this many complete families before using dense matrices (default 1500, 0 uses all)",
    )
    parser.add_argument("--out", required=True, type=Path, help="TSV path for the aggregate checks")
    parser.add_argument(
        "--source",
        choices=("auto", "segments", "trio"),
        default="auto",
        help="Use original between-family segments or the trio covariance matrix with sibling substitutions. "
        "Auto uses segments in new caches and explicitly labels legacy caches.",
    )
    parser.add_argument(
        "--by-family-size",
        action="store_true",
        help="Separate pairs of two single-child families and pairs with only one single-child family",
    )
    a = parser.parse_args(argv)
    try:
        rows = run(
            a.design, seed=a.seed, max_families=a.max_families, source=a.source, stratify=a.by_family_size
        )
    except ValueError as e:
        parser.error(str(e))
    if rows["trios"]["source"] == "trio_legacy":
        import sys

        print(
            "Legacy cache: using the trio covariance matrix. A pair of parents who are siblings "
            "may have a substituted sibling-state relationship. Rebuild design to check the "
            "original segment score.",
            file=sys.stderr,
        )
    a.out.parent.mkdir(exist_ok=True, parents=True)
    with a.out.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["design", *rows["trios"]], delimiter="\t")
        writer.writeheader()
        for label, r in rows.items():
            writer.writerow(dict(design=label, **{k: "NA" if v is None else v for k, v in r.items()}))
    print(
        f"Checked {rows['trios']['families']} complete-parent families. "
        "Sign SDs assume independent complement symmetry. See the balance diagnostics guide."
    )
    return 0
