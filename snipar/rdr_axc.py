"""Exploratory moderation of the IBD slope by a shared family exposure.

Write A_f = A_0 + C_f A_1. We estimate Var(A_0), Cov(A_0,A_1),
Var(A_1), and optionally a constant excess in the sibling slope.
A family's regression covariate and its instrument need not coincide.
"""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from . import rdr, rdr_inputs, rdr_ibd
from .rdr_power import stream

PARAMETERS = ("baseline", "intercept_slope_covariance", "slope_variance", "sibling_excess")
CRITICAL = 1.959963984540054


def _columns(x):
    """Preserve the span of 1,x,x^2 for a binary or continuous x."""
    x = np.asarray(x, dtype=float)
    x = x - x.mean()
    if x.std() > 0:
        x = x / x.std()
    a = np.column_stack((np.ones(len(x)), x, x * x))
    u, s, _ = np.linalg.svd(a, full_matrices=False)
    return u[:, s > 1e-10 * s[0]] * np.sqrt(len(x))


def residuals(y, x, instrument):
    """Adjust the mean for the main effect of a valid instrument and the requested covariates."""
    y = np.asarray(y, dtype=float)
    if not np.isfinite(y).all() or np.isin(y, (0, 1)).all():
        raise ValueError("AxC currently requires a quantitative phenotype")
    if len(y) < 5:
        raise ValueError("Insufficient eligible observations")
    x = np.column_stack((np.ones(len(y)), x))
    if np.linalg.matrix_rank(x) != x.shape[1]:
        raise ValueError("Collinear covariates")
    # A column may already occur in x, or x and x^2 may be aliases.
    x = np.column_stack((x, _columns(instrument)))
    coef, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    e = y - x @ coef
    vp = float(e @ e / len(e))
    if len(e) <= rank or not np.isfinite(vp) or vp <= 1e-20 * np.mean(y**2) or vp <= 0:
        raise ValueError("No residual phenotype variation")
    return e / np.sqrt(vp), vp, int(rank)


def _dyads(chunks, home, e):
    """One product and first stage per family pair, including pairs crossing chunks.

    The design reader guarantees consecutive records for the same dyad.
    At most one partial dyad is retained between input buffers.
    """
    carry = None
    for i, j, channel, q, r in chunks:
        if not len(i):
            continue
        f, g = home[i], home[j]
        if np.any(f == g):
            raise ValueError("Found a sibling comparison among the between-family scores")
        a, b = np.minimum(f, g), np.maximum(f, g)
        k = np.r_[0, 1 + np.flatnonzero((a[1:] != a[:-1]) | (b[1:] != b[:-1]))]
        a, b = a[k], b[k]
        val = np.add.reduceat(q * e[i] * e[j], k)
        raw = np.add.reduceat(q * r, k)
        q2 = np.add.reduceat(q * q, k)
        if carry is not None:
            if carry[:2] == (a[0], b[0]):
                val[0] += carry[2]
                raw[0] += carry[3]
                q2[0] += carry[4]
            else:
                yield tuple(np.asarray([z]) for z in carry)
        carry = (a[-1], b[-1], val[-1], raw[-1], q2[-1])
        if len(a) > 1:
            yield a[:-1], b[:-1], val[:-1], raw[:-1], q2[:-1]
    if carry is not None:
        yield tuple(np.asarray([z]) for z in carry)


def _cross_moments(f, g, mean, instrument, conditional_covariance):
    """Products of posterior means require a posterior covariance correction."""
    x = np.column_stack((np.ones(len(f)), instrument[f] + instrument[g], instrument[f] * instrument[g]))
    t = np.column_stack((np.ones(len(f)), mean[f] + mean[g], mean[f] * mean[g]))
    if conditional_covariance:
        t[:, 2] += np.fromiter(
            (conditional_covariance.get((int(i), int(j)), 0.0) for i, j in zip(f, g)),
            dtype=float,
            count=len(f),
        )
    return x, t


def between(dyads, mean, instrument, conditional_covariance=None):
    """Stream a 3 x 3 first stage, phenotype products, and dyad second moments.

    All six signed classes enter once. No partial-trio regression or ordinary
    RDR equation is included, so a second raw/adjusted TT contrast cannot form.
    """
    lhs = np.zeros(3)
    stage = np.zeros((3, 3))
    gram = np.zeros_like(stage)
    support = np.zeros_like(stage)
    n = 0
    for f, g, y, r, q2 in dyads:
        x, t = _cross_moments(f, g, mean, instrument, conditional_covariance)
        lhs += x.T @ y
        stage += x.T @ (r[:, None] * t)
        u = y[:, None] * x
        gram += u.T @ u
        support += x.T @ (q2[:, None] * x)
        n += len(f)
    if n < 3:
        raise ValueError("Insufficient distinct-family sharing to test moderation")
    return dict(n=n, rhs=lhs, stage=stage, meat=gram, support=support)


def within(sib, home, e, mean, post_var, independent, *, proxy=None):
    """Estimate slope changes in the squared sibling difference.

    A transmitted-allele prediction alone gives only an unweighted equation.
    A separate proxy fixed before meiosis can safely weight sibling sharing.
    The response always uses the posterior mean and posterior second moment.
    """
    i, j, d = sib
    f = home[i]
    if np.any(f != home[j]):
        raise ValueError("Siblings must have the same family identifier")
    if not len(f) or post_var is None:
        return None
    m = mean[f]
    x = _columns(m) if independent else np.ones((len(f), 1))
    if proxy is not None:
        a = np.asarray(proxy, float)[f]
        if not np.isfinite(a).all():
            raise ValueError("Missing pre-transmission proxy")
        x = _columns(a)
    q = np.asarray(d, dtype=float) - np.mean(d)
    raw = -0.5 * (e[i] - e[j]) ** 2
    z = q[:, None] * x
    z -= x @ np.linalg.lstsq(x, z, rcond=None)[0]
    # Drop zero directions, e.g. a binary or nearly constant exposure.
    u, s, _ = np.linalg.svd(z, full_matrices=False)
    z = u[:, s > 1e-10 * max(1.0, s[0])]
    if not z.shape[1]:
        return None
    known = np.column_stack((np.ones(len(m)), 2 * m, m * m + post_var[f], np.ones(len(m))))
    design = q[:, None] * known
    # The variance estimate treats the realized first stage as fixed. Fit
    # the residual nuisance mean from the same polynomial used in z.
    err = raw - x @ np.linalg.lstsq(x, raw, rcond=None)[0]
    score = np.zeros((len(mean), z.shape[1]))
    for k, col in enumerate(z.T):
        score[:, k] = np.bincount(f, weights=col * err, minlength=len(mean))
    return dict(n=len(f), rhs=z.T @ raw, stage=z.T @ design, meat=score.T @ score, score=score)


def _fit(name, rhs, stage, meat, cross, denom, vp):
    """GLS using the working covariance, with a shared denominator in all ratios."""
    scale = np.sqrt(np.maximum(np.diag(meat), 0.0))
    if not np.isfinite(scale).all() or min(scale) <= 0:
        raise ValueError(f"Nonpositive or missing {name} score variance")
    val, vec = np.linalg.eigh(meat / np.outer(scale, scale))
    if val[0] <= 1.0e-10 * val[-1]:
        raise ValueError(f"Rank-deficient {name} score covariance")
    inv = (vec.T / scale) / np.sqrt(val[:, None])
    whitened = inv @ stage
    rank = np.linalg.matrix_rank(whitened)
    if rank != stage.shape[1] or np.linalg.cond(whitened) > 1.0e8:
        raise ValueError(
            f"Weak or singular {name} first stage. Check exposure variation and transmission support"
        )
    transform = np.linalg.pinv(whitened, rcond=1.0e-10) @ inv
    h = transform @ rhs
    raw = transform @ meat @ transform.T
    cv = transform @ cross
    cov = raw - np.outer(h, cv) - np.outer(cv, h) + np.outer(h, h) * denom
    cov = (cov + cov.T) / 2.0
    if not np.isfinite(cov).all() or np.linalg.eigvalsh(cov)[0] <= 0:
        raise ValueError(f"Invalid {name} parameter covariance")
    labels = PARAMETERS[: len(h)]
    rows = list()
    for j, label in enumerate(labels):
        se = math.sqrt(cov[j, j])
        rows.append(
            dict(
                parameter=label,
                estimate=float(h[j]),
                working_se=se,
                lower_95=float(h[j] - CRITICAL * se),
                upper_95=float(h[j] + CRITICAL * se),
                p_two_sided=math.erfc(abs(h[j]) / se / math.sqrt(2)),
                trait_variance_units=float(h[j] * vp),
                trait_variance_units_se=math.sqrt(raw[j, j]) * vp,
            )
        )
    # An unconstrained signed estimator allows the ordinary two-sided
    # quadratic-form test without a nonnegative REML boundary.
    statistic = float(h[1:3] @ np.linalg.solve(cov[1:3, 1:3], h[1:3]))
    return dict(
        fit=name,
        parameters=list(labels),
        rows=rows,
        covariance=cov.tolist(),
        trait_variance_units_covariance=(vp**2 * raw).tolist(),
        axc_chi2=statistic,
        axc_df=2,
        axc_p=float(chi2.sf(statistic, 2)),
        slope_variance_p_increase=0.5 * math.erfc(h[2] / math.sqrt(2 * cov[2, 2])),
        genetic_covariance_psd=bool(min(h[0], h[2]) >= 0 and h[0] * h[2] >= h[1] ** 2),
        rhs=rhs.tolist(),
        first_stage=stage.tolist(),
        score_covariance=meat.tolist(),
        denominator_covariance=cross.tolist(),
        relative_denominator_variance=float(denom),
        coefficients=transform.tolist(),
        condition=float(np.linalg.cond(whitened)),
    )


def solve(b, w, home, e, vp):
    """Fit the between-only model and optionally augment it with sibling sharing."""
    n = len(e)
    u = np.bincount(home, weights=(e**2 - 1.0) / n)
    denom = float(u @ u)
    result = _fit("between", b["rhs"], b["stage"], b["meat"], np.zeros(3), denom, vp)
    fits = [result]
    reason = None
    if w is not None:
        k = len(w["rhs"])
        rhs = np.r_[b["rhs"], w["rhs"]]
        stage = np.vstack((np.column_stack((b["stage"], np.zeros(3))), w["stage"]))
        meat = np.zeros((3 + k, 3 + k))
        meat[:3, :3] = b["meat"]
        meat[3:, 3:] = w["meat"]
        cross = np.r_[np.zeros(3), w["score"][: len(u)].T @ u]
        try:
            fits.append(_fit("with_siblings", rhs, stage, meat, cross, denom, vp))
        except (ValueError, np.linalg.LinAlgError) as error:
            reason = str(error)
    return fits, reason


def _read(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        header = f.readline().strip().split()
        if not header or len(header) != len(set(header)):
            raise ValueError(f"Missing or duplicate column names in {path}")
        for line in f:
            if not line.strip():
                continue
            values = line.strip().split()
            if len(values) != len(header):
                raise ValueError(f"Row width mismatch in {path}. Use NA for missing values")
            yield dict(zip(header, values))


def _number(row, key):
    if key not in row:
        raise ValueError(f"Missing column {key}")
    v = row[key]
    return np.nan if v in rdr.MISSING else rdr_ibd.num(v)


def exposure(path, name, family, ids, *, parental=False, with_proxy=False):
    """Read one exposure, joining on family_id or on the actual child IDs."""
    family = np.asarray(family)
    names, home = np.unique(family, return_inverse=True)
    by_id = dict(zip(ids, home))
    by_family = dict(zip(names, range(len(names))))
    mean = np.full(len(names), np.nan)
    post_var = given = proxy = parent_counts = None
    valid = set()
    for row in _read(path):
        if "family_id" in row:
            k = by_family.get(row["family_id"])
            ident = row["family_id"]
        elif "IID" in row or "id" in row:
            ident = row.get("IID", row.get("id"))
            k = by_id.get(ident)
        else:
            raise ValueError("Expected family_id or a matched id or IID column")
        if k is None:
            continue
        if ident in valid:
            raise ValueError("Duplicate identifier in the moderator file")
        valid.add(ident)
        if parental:
            if "parental" in row:
                v = 0.5 * _number(row, "parental")
            elif "paternal" in row and "maternal" in row:
                v = 0.5 * (_number(row, "paternal") + _number(row, "maternal"))
            else:
                raise ValueError(
                    "A parental PGS file requires parental or both paternal and maternal columns"
                )
        else:
            v = _number(row, name)
        if not np.isfinite(v):
            continue
        for suf in ("_var", "_instrument"):
            if name + suf in row:
                if suf == "_var" and post_var is None:
                    post_var = np.full(len(names), np.nan)
                if suf == "_instrument" and given is None:
                    given = np.full(len(names), np.nan)
        items = [(mean, v)]
        # A PGS export masks untyped parents in the two ID columns. Read
        # those flags, never infer typing from a nonmissing prediction.
        if with_proxy and name + "_proxy" in row:
            if proxy is None:
                proxy = np.full(len(names), np.nan)
            items.append((proxy, _number(row, name + "_proxy")))
        elif with_proxy and parental and {"FATHER_ID", "MOTHER_ID", "paternal", "maternal"} <= row.keys():
            if proxy is None:
                proxy = np.full(len(names), np.nan)
                parent_counts = np.full(len(names), np.nan)
            present = [
                score
                for key, score in (("FATHER_ID", "paternal"), ("MOTHER_ID", "maternal"))
                if row[key] not in rdr.MISSING
            ]
            items.extend(
                [
                    (proxy, 0.5 * sum(_number(row, col) for col in present)),
                    (parent_counts, float(len(present))),
                ]
            )
        if post_var is not None:
            items.append((post_var, _number(row, name + "_var")))
        if given is not None:
            items.append((given, _number(row, name + "_instrument")))
        for a, b in items:
            if not np.isfinite(b) or (a is post_var and b < 0):
                raise ValueError(f"Missing instrument or invalid posterior variance for {name}")
            if np.isfinite(a[k]) and not np.isclose(a[k], b, atol=1e-8, rtol=1e-6):
                raise ValueError(
                    "A family must have one common exposure and one set of conditional moments"
                )
            a[k] = b
    if not np.isfinite(mean).any():
        raise ValueError(f"No family exposures matched for {name}")
    base = (names, home, mean, post_var, given)
    return (*base, proxy, parent_counts) if with_proxy else base


def _posterior_pairs(path, name, names, post_var):
    if path is None:
        return {}
    if post_var is None:
        raise ValueError("Include posterior variances when specifying covariance between families")
    loc = {v: i for i, v in enumerate(names)}
    pairs = {}
    for row in _read(path):
        if not {"family_id1", "family_id2", name} <= row.keys():
            raise ValueError(f"Expected family_id1, family_id2 and {name} in the posterior covariance file")
        i, j = loc.get(row["family_id1"]), loc.get(row["family_id2"])
        if i is None or j is None or not (np.isfinite(post_var[i]) and np.isfinite(post_var[j])):
            continue
        key = tuple(sorted((i, j)))
        if i == j or key in pairs:
            raise ValueError("Duplicate or self pair in posterior covariance")
        v = _number(row, name)
        if not np.isfinite(v) or abs(v) > math.sqrt(post_var[i] * post_var[j]) + 1.0e-12:
            raise ValueError("Invalid posterior covariance for this pair of families")
        pairs[key] = v
    return {key: value for key, value in pairs.items() if value}


def analyse(
    des,
    data,
    family,
    y,
    x,
    *,
    path,
    name,
    imputed,
    parental=False,
    posterior_pairs=None,
    duo_independent=False,
    center=None,
):
    names, homes, m, v, given, proxy, parent_counts = exposure(
        path, name, family, des.ids, parental=parental, with_proxy=True
    )
    valid = np.isfinite(y) & np.isfinite(x).all(axis=1) & np.isfinite(m[homes])
    home = homes[valid]
    if len(home) < 5:
        raise ValueError("Insufficient matched family exposures")
    unique, first = np.unique(home, return_index=True)
    if center is None:
        center = float(m[unique].mean())
    if not np.isfinite(center):
        raise ValueError("The moderator center must be finite")
    m = m - center
    if np.std(m[unique]) <= 0:
        raise ValueError("No variation in the family moderator")
    instrument = m.copy()
    excluded = 0
    proxy_type = "none"
    if parent_counts is not None:
        expected = np.array(
            [{"sib": 0, "duo": 1, "trio": 2}.get(k, -1) for k in data["parent_modes"][valid]]
        )
        if np.any(expected != parent_counts[home]):
            raise ValueError("Observed parent IDs in the PGS file disagree with the IBD pedigree")
        proxy -= 0.5 * center * parent_counts
        if not np.allclose(
            proxy[unique[parent_counts[unique] == 2]],
            m[unique[parent_counts[unique] == 2]],
            rtol=1e-6,
            atol=1e-8,
        ):
            raise ValueError("The parental sum and separately observed PGSs disagree")
        proxy_type = "observed_parent_pgs"
    elif proxy is not None:
        proxy_type = "external_pretransmission"
    if imputed:
        if given is not None:
            instrument = given
            mode = "external_instrument"
        else:
            # In a sibship missing both parents, the score must be invariant
            # to relabelling siblings. An observed parental score is fixed.
            # For duos this alone does not center the typed parent's meiosis.
            parent_modes = data["parent_modes"][valid]
            if not np.isin(parent_modes, ["sib", "duo", "trio"]).all():
                raise ValueError("The imputed score requires a design with known parental availability")
            if np.any(parent_modes != parent_modes[first][np.searchsorted(unique, home)]):
                raise ValueError("Inconsistent parental availability within a family")
            if v is not None and np.any(v[home[parent_modes == "trio"]] > 0):
                raise ValueError("Trio parental scores must be observed or use an external instrument")
            duo = unique[parent_modes[first] == "duo"]
            mode = "symmetric_with_typed_independence" if duo_independent else "symmetric"
            if not duo_independent:
                if proxy is None:
                    instrument[duo] = 0.0
                    excluded = len(duo)
                else:
                    instrument[duo] = proxy[duo]
                    mode = "symmetric_with_parental_proxy"
        pcov = _posterior_pairs(posterior_pairs, name, names, v)
    else:
        if given is not None or v is not None or proxy is not None:
            raise ValueError(
                f"Mark {name} as imputed when supplying posterior variances, instruments or proxies"
            )
        v = np.zeros(len(m))
        pcov = {}
        mode = "measured"
    e, vp, rank = residuals(y[valid], x[valid], instrument[home])
    remap = np.full(len(valid), -1, dtype=np.int64)
    remap[valid] = np.arange(len(e))
    sib = data["sib"]
    si, sj = remap[sib[:, 0].astype(int)], remap[sib[:, 1].astype(int)]
    use = (si >= 0) & (sj >= 0)
    with stream._read(data["stream"]) as db:
        chunks = stream._batches(db, data["metadata"], remap, home)
        stats = between(_dyads(chunks, home, e), m, instrument, pcov)
    sib_use = use.copy()
    sib_v = v
    if v is None:
        # An observed midparent needs no variance file. Keep just families
        # with two flagged observed scores for this extra sibling regression.
        sib_use[:] = False
        if parent_counts is not None:
            sib_use[use] = parent_counts[home[si[use]]] == 2
            if sib_use.any():
                sib_v = np.zeros(len(m))
    w = within((si[sib_use], sj[sib_use], sib[sib_use, 3]), home, e, m, sib_v, not imputed, proxy=proxy)
    fits, reason = solve(stats, w, home, e, vp)
    if w is None:
        reason = (
            "A posterior variance is needed for the sibling equation"
            if sib_v is None
            else "No variation in measured sibling sharing"
        )
    return dict(
        moderator=name,
        center=float(center),
        families=len(unique),
        people=len(e),
        measured_sibling_pairs=int(use.sum()),
        sibling_pairs_used=0 if w is None else int(sib_use.sum()),
        parental_proxy=proxy_type,
        sibling_moments=0 if w is None else int(len(w["rhs"])),
        family_pairs=stats["n"],
        missing_moderator=int((np.isfinite(y) & np.isfinite(x).all(axis=1) & ~np.isfinite(m[homes])).sum()),
        residual_variance=vp,
        mean_rank=rank,
        instrument=mode,
        duo_families_with_zero_moderator_instrument=excluded,
        posterior_variances=v is not None and imputed,
        posterior_covariances=len(pcov),
        zero_conditional_covariance_for_unlisted_pairs=bool(imputed),
        q_squared_gram=stats["support"].tolist(),
        fits=fits,
        sibling_limit=reason,
    )


def _write(path, results):
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = [
        "trait",
        "moderator",
        "fit",
        "people",
        "families",
        "center",
        "parameter",
        "estimate",
        "working_se",
        "lower_95",
        "upper_95",
        "p_two_sided",
        "trait_variance_units",
        "trait_variance_units_se",
        "axc_chi2",
        "axc_df",
        "axc_p",
        "genetic_covariance_psd",
    ]
    with Path(str(path) + ".axc.tsv").open("w", newline="") as f, Path(
        str(path) + ".axc_covariance.tsv"
    ).open("w", newline="") as h:
        table = csv.DictWriter(f, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        table.writeheader()
        matrix = csv.writer(h, delimiter="\t", lineterminator="\n")
        matrix.writerow(
            [
                "trait",
                "moderator",
                "fit",
                "parameter1",
                "parameter2",
                "covariance",
                "trait_variance_units_covariance",
            ]
        )
        for r in results["analyses"]:
            for fit in r["fits"]:
                for j, row in enumerate(fit["rows"]):
                    table.writerow({**r, **fit, **row, "trait": results["trait"]})
                    for k, name in enumerate(fit["parameters"]):
                        matrix.writerow(
                            [
                                results["trait"],
                                r["moderator"],
                                fit["fit"],
                                row["parameter"],
                                name,
                                fit["covariance"][j][k],
                                fit["trait_variance_units_covariance"][j][k],
                            ]
                        )
    Path(str(path) + ".axc.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


def arguments(parser, standalone=False):
    source = parser.add_mutually_exclusive_group(required=standalone)
    source.add_argument(
        "--moderators",
        type=Path,
        metavar="FILE",
        help="Optional family_id table for experimental AxC estimation",
    )
    source.add_argument(
        "--parental-pgs",
        type=Path,
        metavar="FILE",
        help="Read an observed or imputed midparent score from a pgs.py output",
    )
    parser.add_argument("--moderator", nargs="+", help="Family-level columns to analyse separately")
    parser.add_argument(
        "--imputed",
        nargs="+",
        default=[],
        metavar="COLUMN",
        help="Posterior means. COLUMN_var supplies conditional variance, COLUMN_proxy a centered pre-transmission score",
    )
    parser.add_argument(
        "--posterior-covariance",
        type=Path,
        help="Sparse conditional covariances. Unlisted pairs have covariance zero",
    )
    parser.add_argument(
        "--duo-independent",
        action="store_true",
        help="Assert that parental imputation is independent of the typed side's transmissions",
    )
    parser.add_argument(
        "--moderator-center",
        type=float,
        help="Common reference on the input scale. Default is the mean across measured families",
    )


def validate(a):
    has_pgs = a.parental_pgs is not None
    if has_pgs:
        if a.moderator or a.imputed:
            raise ValueError("--parental-pgs reads the midparent score automatically")
        return
    if bool(a.moderators) != bool(a.moderator):
        raise ValueError("Supply --moderators FILE and --moderator COLUMN together")
    cols = a.moderator or []
    if len(set(cols)) != len(cols) or not set(a.imputed) <= set(cols):
        raise ValueError("Use distinct moderator names and mark imputed columns by those names")
    if not a.imputed and (a.posterior_covariance or a.duo_independent):
        raise ValueError("Posterior options require an imputed moderator")
    if not cols and a.moderator_center is not None:
        raise ValueError("A moderator center requires a moderator")


def run(a, des=None, y=None, x=None):
    validate(a)
    if des is None:
        des = rdr.load_design(a.design, memory=False)
        y, x = rdr.phenotypes(des, a.phenotypes, a.trait, a.covariates, **rdr_inputs.sample_options(a))
    from .rdr_power.cli import read_edges

    data, family = read_edges(a.design, des, stream=True)
    parental = a.parental_pgs is not None
    names = ["midparent"] if parental else a.moderator
    results = dict(
        trait=a.trait,
        covariates=a.covariates,
        experimental=True,
        working_covariance="independent nuclear families, empirical family and family-pair products",
        score_scale="input units, residual phenotype variance",
        analyses=[],
    )
    for name in names:
        r = analyse(
            des,
            data,
            family,
            y,
            x,
            path=a.parental_pgs or a.moderators,
            name=name,
            imputed=parental or name in a.imputed,
            parental=parental,
            posterior_pairs=a.posterior_covariance,
            duo_independent=a.duo_independent,
            center=a.moderator_center,
        )
        results["analyses"].append(r)
        print(
            f"Exploratory AxC for {name} in {r['families']} families, between-family P={r['fits'][0]['axc_p']:.5g}"
        )
        if r["sibling_limit"]:
            print(f"AxC sibling equation unavailable for {name}. {r['sibling_limit']}")
    _write(a.out, results)
    return results


def main(argv=None):
    p = argparse.ArgumentParser(prog="snipar-rdr axc", description=__doc__)
    p.add_argument("--phenotypes", "--phenofile", required=True, type=Path)
    for k in ("design", "out"):
        p.add_argument("--" + k, required=True, type=Path)
    p.add_argument("--pheno", "--phen", "--trait", dest="trait", required=True)
    rdr_inputs.add_sample_options(p)
    p.add_argument("--covariates", nargs="*", default=[])
    arguments(p, standalone=True)
    try:
        run(rdr_inputs.resolve_columns(p.parse_args(argv)))
    except (OSError, KeyError, ValueError, TypeError, np.linalg.LinAlgError) as exc:
        p.error(str(exc))
