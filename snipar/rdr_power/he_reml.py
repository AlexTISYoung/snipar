"""Prespecified combinations of direct between-family HE and converged REML scores."""
from hashlib import sha256
import json
import math

import numpy as np

from .ibd_weights import evaluate_weights, fit_weights


ONE_PARENT = ("sib_duo", "duo_duo", "duo_trio")
ALL_BETWEEN = ("sib_sib", "sib_duo", "sib_trio", "duo_duo", "duo_trio", "trio_trio")
COMPARISONS = {
    base + suffix: reml + between
    for base, reml in (("sibling", ("sibling_reml",)),
                       ("sibling_trio", ("sibling_reml", "trio_reml")))
    for suffix, between in (("", ()), ("_one_parent", ONE_PARENT), ("_all_between", ALL_BETWEEN))
}
NATIVE = {"sibling_reml": "sibship_fisher", "trio_reml": "rdr_fisher"}


def _unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate fixed-weight JSON key {key!r}")
        result[key] = value
    return result


def read_fixed(path, denominator):
    """Validate the manifest once before any fits and retain the exact input digest."""
    raw = path.read_bytes()
    data = json.loads(raw, object_pairs_hook=_unique_keys)
    if not isinstance(data, dict) or data.get("denominator") != denominator:
        raise ValueError("Fixed-weight denominator must match --duo-trio-denominator")
    methods = data.get("weights")
    if not isinstance(methods, dict) or not methods or methods.keys() - COMPARISONS.keys():
        raise ValueError("Expected a nonempty 'weights' object indexed by named HE/REML comparisons")
    for name, weights in methods.items():
        if not isinstance(weights, dict) or set(weights) != set(COMPARISONS[name]):
            raise ValueError(f"Fixed-weight components do not match {name}")
        if not all(type(v) in (int, float) and math.isfinite(v) for v in weights.values()):
            raise ValueError(f"Fixed weights must be finite numbers in {name}")
        if not math.isclose(math.fsum(weights.values()), 1., rel_tol=0., abs_tol=1e-12):
            raise ValueError(f"Signed fixed weights must sum to one in {name}")
    return dict(sha256=sha256(raw).hexdigest(), denominator=denominator, weights=methods)


def comparisons(labels, values, one_step, traces, samples, response, pilot, vp, working, fixed):
    """Use only small submatrices of the bank already fit on this roster."""
    estimates = {}
    diagnostics = dict(unavailable={}, fits={})
    if fixed is not None:
        diagnostics["fixed_manifest"] = fixed
    for method, required in COMPARISONS.items():
        native = [NATIVE.get(key, key) for key in required]
        for frozen in (False, True):
            if frozen and (fixed is None or method not in fixed["weights"]):
                continue
            if not frozen and not working:
                continue
            name = "he_reml_" + method + ("_fixed" if frozen else "")
            missing = [key for key in native if key not in labels]
            if missing:
                diagnostics["unavailable"][name] = dict(missing_components=missing)
                continue
            ix = [labels.index(key) for key in native]
            try:
                if frozen:
                    w = np.array([fixed["weights"][method][key] for key in required])
                    h, se, info = evaluate_weights(traces, samples, values, ix, w, response, vp)
                else:
                    w, h, se, info = fit_weights(traces, samples, values, ix, pilot, response, vp)
                    info["weight_pilot_h2"] = pilot
            except (ValueError, np.linalg.LinAlgError) as error:
                diagnostics["unavailable"][name] = dict(reason=str(error))
                continue
            estimates[name] = dict(h2=h, additive_variance=h*vp, working_se=se,
                                   ibd_working_se=se, ibd_working_se_mcse=info["numerical_se_mcse"],
                                   weights=dict(zip(native, w.tolist())),
                                   one_step_h2_at_same_weights=float(w @ one_step[ix]))
            diagnostics["fits"][name] = info
    return estimates, diagnostics
