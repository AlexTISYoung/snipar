"""Fit the joint quadratic estimator and its matched existing-method comparators."""
import argparse
import csv
import json
import sqlite3
import sys
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import LinAlgError
from scipy.stats import norm, t as tdist

from snipar import rdr_blocks, rdr_inputs, resources
from snipar.rdr import load_design, phenotypes
from .bank import BASIC, bank, gls_mean_kernel, origin_bank, pooled_origin_combinations
from .deletions import ordered_refits, protect_inputs, worker_count
from .principal_kinship import CertifiedKinship
from .quadratic import gram_terms, weighting
from .sibship import SibshipDesign
from .trio_design import TrioDesign
from .trio_score import DISJOINT, LABEL as ADJUSTED_TT, adjusted_score

NAMES = [*BASIC, "sibship_fisher", "rdr_fisher"]
EXISTING = ("within", "within_sum", "trio_rdr", "sibship_fisher", "rdr_fisher")


def read_edges(path, design, *, stream=False):
    with sqlite3.connect(path) as db:
        packed = rdr_blocks.is_packed(getattr(design, "metadata", {}))
        size = 0 if stream else (design.metadata["cross_pairs"] if packed else
                                 db.execute("SELECT COUNT(*) FROM cross_pairs").fetchone()[0])
        arrays = [np.empty(size, dtype=k) for k in (np.int32, np.int32, np.int8, float, float)]
        if not stream:
            if packed:
                source = rdr_blocks.blocks(db, design.metadata)
            else:
                cur = db.execute("SELECT i,j,channel,q,r FROM cross_pairs")
                source = (np.asarray(rows).T for rows in iter(lambda: cur.fetchmany(65536), []))
            k=0
            for batch in source:
                stop=k+len(batch[0])
                for a, col in zip(arrays, batch):
                    a[k:stop]=col
                k=stop
        has_self=any(row[1]=="r_self" for row in db.execute("PRAGMA table_info(sib_pairs)"))
        col="r_self" if has_self else "r"
        sib=np.asarray(db.execute("SELECT i,j,r,"+col+" FROM sib_pairs").fetchall(),dtype=float).reshape(-1,4)
        roster_columns={row[1] for row in db.execute("PRAGMA table_info(people)")}
        mode_column="mode" if "mode" in roster_columns else "NULL"
        roster=db.execute("SELECT family,"+mode_column+" FROM people ORDER BY person").fetchall()
        fam=[z[0] for z in roster]
        modes={z[1] for z in roster}
        singleton=(len(fam)==len(set(fam)) and modes <= {"duo","trio"})
    source = dict(stream=Path(path), metadata=design.metadata) if stream else {}
    return dict(zip(("i","j","chan","q","r"),arrays),ids=design.ids,sib=sib,**source,
                parent_modes=np.asarray([z[1] for z in roster]), singleton_parent_design=singleton),np.asarray(fam)


def read_origin_edges(path, design):
    """Load origin rows, including dyads that canceled in the pooled design."""
    query = "SELECT i,j,channel,q,r,q_pp,q_pm,q_mp,q_mm,q_u FROM origin_cross_pairs"
    with sqlite3.connect(path) as db:
        if not db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='origin_cross_pairs'").fetchone():
            raise ValueError("Origin-resolved fitting needs a cache built with design --origin-resolved")
        n = db.execute("SELECT COUNT(*) FROM origin_cross_pairs").fetchone()[0]
        arrays = [np.empty(n, dtype=t) for t in (np.int32, np.int32, np.int8, float, float)]
        scores = np.empty((n, 5))
        cur = db.execute(query)
        start = 0
        while batch := cur.fetchmany(32768):
            stop = start + len(batch)
            block = np.asarray(batch)
            for col, array in enumerate(arrays):
                array[start:stop] = block[:, col]
            scores[start:stop] = block[:, 5:]
            start = stop
    return dict(zip(("i", "j", "chan", "q", "r"), arrays), ids=design.ids, q_origin=scores)


def read_trios(path,design):
    if path:
        from snipar.rdr_trios import from_npz
        g=from_npz(path,design)
    else:
        g=design.trios
    if g is None or not len(g.people):
        return None
    locate={j:i for i,j in enumerate(g.people)}
    pairs=[sorted((locate[i],locate[j])) for i,others in g.excluded.items() for j in others
           if i in locate and j in locate]
    disjoint = getattr(g, "between_excluded", None)
    if disjoint is not None:
        disjoint = np.asarray([(locate[i], locate[j]) for i, j in disjoint], dtype=int).reshape(-1, 2)
    return dict(ids=np.asarray(design.ids)[g.people],between_excluded=disjoint,R=g.r.tocsr(),B=g.b.tocsr(),C=g.c.tocsr(),
                excluded=np.asarray(pairs,dtype=int).reshape(-1,2))


def estimate(database, edges, families, trios, ids, y, x, sib_params, trio_params, grm=None, joint12=False,
             duo_trio_denominator="qr", origin_resolved=False, ibd_working_se=False, ibd_se_probes=128, ibd_se_seed=87131,
             converged_components=False, ibd_working_weights=False, return_fixed_anchor=False, *,
             native_anchor=False, matrix_free_anchor=False, lanczos="auto", converged_kernels=False, one_step=False, converged_nine=False,
             he_reml_comparisons=False, he_reml_fixed=None, dense_budget_bytes=None, compressed_working_gram=None, dense_trio_reml=False,
             trio_score='adjusted', trio_solver='auto', binary_outcome=None, sibling_differences=False,
             converge_trio=False, primary_origin=False, sibling_only=False):
    if sibling_only and (not joint12 or one_step or converged_nine or converged_components
                         or converged_kernels or converge_trio or origin_resolved or ibd_working_weights
                         or ibd_working_se or binary_outcome is not None or return_fixed_anchor):
        raise ValueError("The sibling-only pool requires a standard quantitative joint12 fit")
    if converge_trio and (one_step or converged_nine or converged_components or converged_kernels
                           or ibd_working_weights or return_fixed_anchor):
        raise ValueError("Automatic trio convergence cannot override an explicit estimator")
    if primary_origin and not origin_resolved:
        raise ValueError("Primary origin weights require the origin bank")
    if trio_score not in {'adjusted', 'omit', 'raw'}:
        raise ValueError('trio_score must be adjusted, omit or raw')
    # Explicit origin scores also support the pooled solver policy. Fits
    # requiring an explicit influence operator retain the spectral route.
    origin_solver = (origin_resolved and not (ibd_working_se or ibd_working_weights
                                               or return_fixed_anchor or binary_outcome is not None))
    if lanczos == "auto" and not origin_solver and ("stream" not in edges or return_fixed_anchor):
        lanczos = None
    if lanczos is not None and not origin_solver and ("stream" not in edges or return_fixed_anchor):
        raise ValueError("Lanczos requires streamed joint12 or quantitative origin scores without a marker anchor or fitted IBD weights")
    if converged_kernels and (ibd_working_weights or return_fixed_anchor):
        raise ValueError("Converged kernels with sibship weights cannot use fitted IBD weights or a fixed marker anchor")
    if native_anchor and (not return_fixed_anchor or ibd_working_weights or converged_components or origin_resolved):
        raise ValueError("The native marker anchor requires the pooled joint12 score")
    anchor_pilot = (.4, .6) if return_fixed_anchor and not native_anchor else None
    if matrix_free_anchor and (not return_fixed_anchor or "stream" not in edges):
        raise ValueError("A matrix-free score requires a streamed pooled design and return_fixed_anchor")
    if matrix_free_anchor and grm is None and not native_anchor:
        raise ValueError("A streamed marker score requires observed diploid IBD and a pooled design")
    if dense_budget_bytes is None and "stream" not in edges and grm is not None:
        # Optional dense traces must still pass the fill and live reservation
        # checks in contrast.py and ibd_weights.py.
        dense_budget_bytes = min(2048 * 2**20, resources.get_memory_budget() // 4)
    dense_options = {"dense_budget_bytes": dense_budget_bytes} if dense_budget_bytes else {}
    if (he_reml_comparisons or he_reml_fixed is not None) and not ibd_working_weights:
        raise ValueError("HE/REML comparisons require --ibd-working-weights")
    if he_reml_fixed is not None and he_reml_fixed["denominator"] != duo_trio_denominator:
        raise ValueError("Fixed-weight denominator differs from duo_trio_denominator")
    if ibd_working_weights and grm is None:
        raise ValueError("Fitted IBD weights require the observed --grm")
    if one_step and (converged_components or converged_kernels or ibd_working_weights):
        raise ValueError("The one-step estimator cannot be combined with iterated REML options")
    # A standard fit takes one whole-sibship and one trio scoring step.
    # Iteration of the sibling-contrast likelihood is independent of this switch.
    if converged_nine and (one_step or converged_components or converged_kernels or
                           ibd_working_weights or origin_resolved or trio_score == "raw"
                           or (return_fixed_anchor and not native_anchor)):
        raise ValueError("Converged nine requires the pooled, adjusted IBD analysis")
    if converged_nine and not (joint12 or grm is not None):
        raise ValueError("Converged nine is available in joint12")
    use_nine = False
    fitted_influences = converged_kernels or ibd_working_weights
    converged_components = converged_components or fitted_influences
    if dense_trio_reml and not (converged_components or converged_nine):
        raise ValueError("The dense trio solver requires converged components or fitted IBD weights")
    if converged_components and not (joint12 or grm is not None):
        raise ValueError("Converged covariance components are available in joint12")
    # IDs include phenotyped singletons with an observed parent.
    n=len(y); x=np.column_stack((np.ones(n),x))
    if n<3 or np.linalg.matrix_rank(x)<x.shape[1]:
        raise ValueError("Insufficient complete observations or collinear covariates")
    beta=np.linalg.lstsq(x,y,rcond=None)[0]
    e=y-x@beta
    vp=float(e@e/n)
    if vp<=0:raise ValueError("Zero residual phenotype variance")
    duo_trio_stage = {}
    kernels,den,counts,(si,sj)=bank(edges,trios,ids,strict=False,
                                   duo_trio_denominator=duo_trio_denominator,
                                   duo_trio_summary=duo_trio_stage)
    # The streaming reducer removes the extra sibling comparison before
    # forming the native score. It can therefore be reported in the same fit.
    include_measured = bool(sibling_differences and joint12 and not ibd_working_weights
                            and binary_outcome is None and len(si) >= 2
                            and (not return_fixed_anchor or (native_anchor and matrix_free_anchor)))
    blocks = None
    if binary_outcome is not None:
        from .binary import FamilyEntries
        blocks = FamilyEntries(n,(si,sj))
        if joint12 and not ibd_working_weights:
            blocks.prepare_pairs(e/np.sqrt(vp))
    notes={}
    sib=None
    if len(si):
        try:
            design=SibshipDesign.from_sqlite(database,ids)
            fitted=design.kernel(sib_params)
            sib=gls_mean_kernel(ids,ids,fitted.matrix,fitted.u)
        except (LinAlgError,ValueError) as err:
            notes['sibship_fisher']=str(err)
    kernels.append(sib)
    rdr=None
    if trios is not None:
        select=np.flatnonzero(np.isin(trios['ids'],ids))
        if len(select)>=4:
            use_nine = bool(converged_nine and sib is not None and len(select) < n
                            and not edges.get("singleton_parent_design", False))
            solver = "dense" if dense_trio_reml else trio_solver
            try:
                trio_design = TrioDesign.prepare(trios, select, ids, solver=solver,
                                                 converged=converged_components or use_nine or converge_trio)
            except MemoryError as err:
                if not (use_nine or converge_trio):
                    raise
                # The automatic solver can have room for the pilot but not
                # for the likelihood factorization. Both must fit the budget.
                notes["trio_fallback" if converge_trio else "converged9_fallback"] = str(err)
                use_nine = converge_trio = False
                trio_design = TrioDesign.prepare(trios, select, ids, solver=solver, converged=False)
            notes["trio_solver"] = trio_design.diagnostics
            try:
                rdr = trio_design.pilot(ids, trio_params)
            except (LinAlgError,ValueError) as err:
                notes['rdr_fisher']=str(err)
            if rdr is None:
                use_nine = False
            if not (converged_components or use_nine or converge_trio) or rdr is None:
                del trio_design
    if converge_trio and rdr is None:
        notes["trio_fallback"] = notes.get("rdr_fisher", "no estimable complete-trio covariance")
        converge_trio = False
    kernels.append(rdr)
    # Ordinary RDR and its covariance score already use complete trios.
    # Keep the disjoint regression for the within/between test only. Retain
    # both historical labels so that saved component summaries can be replayed.
    component_names = list(NAMES)
    # A failed likelihood or rank-deficient trio regression must not silently
    # restore the unadjusted moment. A streamed raw score can be discovered
    # after the trio kernels have been built.
    guarded = trio_score != "raw"
    singleton = bool((joint12 or grm is not None) and edges.get("singleton_parent_design", False))
    if trio_score == "adjusted" and not singleton and (joint12 or grm is not None):
        adjusted, report = adjusted_score(trios, ids, families, len(si))
        notes["between_trios"] = report
        if adjusted is not None:
            kernels.append(adjusted)
            component_names.append(ADJUSTED_TT)
    elif guarded:
        notes["between_trios"] = dict(used=False, reason="singleton design" if singleton else
                                      "requested omission" if trio_score == "omit" else "no sharing test")
    elif trio_score == "raw":
        notes["between_trios"] = dict(used=False, reason="legacy raw score, vulnerable to parental imbalance")
    reduced = None
    # Preserve a pure between-trio score for the within/between comparison.
    # It is deliberately excluded from every original fitting group and pilot.
    if ((joint12 or grm is not None) and trio_score == "adjusted" and trios and ADJUSTED_TT not in component_names
            and notes["between_trios"].get("reason") in {
                "singleton design", "no measured sibships or complete trios",
                "no measured complete-trio sibling pairs", "all measured sibling pairs are complete trios"}):
        extra, report = adjusted_score(trios, ids, families, len(si), comparison_only=True)
        notes["sharing_trios"] = report
        if extra is not None:
            kernels.append(extra)
            component_names.append(DISJOINT)
    component_fits = {}
    if converged_components or use_nine or converge_trio:
        from .converged import BlockREML
        kernel_options = {"return_kernel": True} if fitted_influences or use_nine or converge_trio else {}
        try:
            if sib is not None and not converge_trio:
                component_fits["sibship_fisher"] = BlockREML(design.groups, x, y).fit(
                    sib_params, ("a", "h", "e"), **kernel_options)
            if rdr is not None:
                component_fits["rdr_fisher"] = trio_design.fit(ids, x, y, trio_params, **kernel_options)
        except (ValueError, LinAlgError, FloatingPointError, MemoryError) as err:
            if not (use_nine or converge_trio):
                raise
            # Install neither fitted kernel if one component was not estimable.
            notes["trio_fallback" if converge_trio else "converged9_fallback"] = str(err)
            component_fits.clear()
            use_nine = converge_trio = False
        finally:
            if rdr is not None:
                del trio_design
    if use_nine or converge_trio:
        converged_components = converged_kernels = fitted_influences = True
    if converged_components:
        if not component_fits and not ibd_working_weights:
            raise ValueError("No identifiable whole-sibship or complete-trio covariance component")
        # The stream consumes the likelihood operators while computing
        # cross-traces, including those with the sibling-contrast fit. Install
        # the fitted kernels now, preserving the original one-step pilot.
        for label, details in component_fits.items():
            j = component_names.index(label)
            details["one_step_h2"] = float(kernels[j].values(e) / vp)
            details["converged_h2"] = float(details["coefficients"]["a"] / vp)
            if fitted_influences:
                kernels[j] = details.pop("kernel")
        del sib, rdr
        notes["converged_components"] = dict(
            fits=component_fits, working_influences="pilot Fisher kernels",
            working_weights="same pilot inputs and covariance as the one-step bank")
        if fitted_influences:
            notes["converged_components"].update(
                working_influences="expected Fisher at converged REML fits",
                working_weights=("fitted genome-wide IBD + sibship + residual" if ibd_working_weights
                                 else "sibship covariance with converged Fisher kernels"))
        if converged_kernels:
            notes["converged_components"]["converged_kernels"] = True
    if "stream" in edges:
        if not joint12 or origin_resolved or ibd_working_se or ibd_working_weights:
            raise ValueError("Streamed pair summaries require pooled joint12 with sibling working covariance")
        from .stream import reduce
        reduced = reduce(edges, ids, families, x, e, kernels, den, counts, si, sj, grm,
                         duo_trio_denominator, duo_trio_stage,
                         fixed_pilot=anchor_pilot, native_anchor=native_anchor,
                         matrix_free_anchor=matrix_free_anchor, lanczos=lanczos, binary_blocks=blocks,
                         sibling_differences=include_measured)
        available = reduced.available
        notes["pair_evaluation"] = reduced.diagnostics
        notes["working_gram_evaluation"] = "streamed_projection"
    else:
        available=[i for i,z in enumerate(kernels) if z is not None]
    labels=[component_names[i] for i in available]; scored=[kernels[i] for i in available]
    # Sharing diagnostics need the full covariance, including cross-terms
    # with the comparison score. Restrict only the pooling indices and pilot.
    baseline = [i for i, name in enumerate(labels) if name not in (ADJUSTED_TT, DISJOINT)]
    response = np.ones(len(scored))
    origin_stages = {}
    if origin_resolved:
        resolved = edges.get("origin_edges", edges)
        if "q_origin" not in resolved:
            raise ValueError("Expected origin-specific IBD columns from design --origin-resolved")
        new_labels, new_scores, derivatives, origin_stages = origin_bank(
            resolved, ids, duo_trio_denominator=duo_trio_denominator,
            include_trio_trio=not guarded)
        labels.extend(new_labels)
        scored.extend(new_scores)
        response = np.r_[response, derivatives]
    if not scored:
        raise ValueError("No informative sibling, complete-trio or cross-family scores")
    values=(reduced.numerators if reduced is not None else np.array([k.values(e) for k in scored]))/vp
    pilot_values = values.copy()
    for label, details in component_fits.items():
        j = labels.index(label)
        pilot_values[j] = details["one_step_h2"]
        values[j] = details["converged_h2"]
    evaluate_gram = gram_terms
    if compressed_working_gram is None:
        compressed_working_gram = n >= 512 or origin_resolved
    if compressed_working_gram and reduced is None:
        from .projected_gram import gram_terms as evaluate_gram
        notes["working_gram_evaluation"] = "compressed_projection"
    addition = None
    comparison_skip = None
    if reduced is not None:
        g = reduced.gram
        addition = reduced.sharing_addition
    else:
        home = np.unique(families, return_inverse=True)[1]
        extended = None
        if include_measured:
            from .measured import Addition, explicit_bytes, materialize
            from snipar.resources import get_memory_budget
            # Only relevant with explicit kernels, e.g. --ibd-working-se.
            # Keep the main fit available if the extra sparse matrix could
            # expand beyond the remaining memory. A replay can stream it.
            if explicit_bytes(home, len(edges["i"])) <= get_memory_budget():
                extended = materialize(edges, ids, home, den)
            else:
                comparison_skip = ("Insufficient memory for the explicit sibling comparison. "
                                   "Use sharing-test --sibling-differences with the original design and phenotypes.")
        ops = scored if extended is None else [*scored, extended[0]]
        g = evaluate_gram(ops, home, None if x.shape[1] == 1 else x)
        if extended is not None:
            extra, first = extended
            addition = Addition(extra.values(e), first, g[:, -2, :].copy())
            keep = [*range(len(scored)), len(scored) + 1]
            g = g[:, keep][:, :, keep]
            del ops, extended, extra
    rho=float(np.clip((e[si]@e[sj]/len(si))/vp,0,.95)) if len(si) else 0.
    pilot_value = values[labels.index('within')] if 'within' in labels else (np.median(pilot_values[baseline]) if baseline else 0.)
    h0=float(np.clip(pilot_value,0,1))
    group={m:[k for k,s in enumerate(labels) if s in eligible] for m,eligible in
           [('joint',NAMES),('existing',EXISTING),('sibling',('within','within_sum','sibship_fisher')),
            ('rdr',('trio_rdr','rdr_fisher'))]}
    joint12 = joint12 or grm is not None
    # In singleton-only designs the historical joint row is the explicit
    # comparator for joint12_raw. Neither enters the reduced primary row.
    if guarded and not singleton:
        group["joint"] = [j for j in baseline if labels[j] != "trio_trio"]
    if joint12 and grm is None and not singleton and reduced is None:
        raise ValueError("joint12 needs the observed --grm on designs with typed sibships")
    if joint12:
        group["joint12"] = baseline.copy()
    contrast = None
    fixed_gram = g if return_fixed_anchor else None
    fixed_contrast = None
    dense_fixed_contrast = None
    if ibd_working_se and grm is None:
        raise ValueError("IBD working SEs require the observed --grm")
    checked_model = None
    if reduced is None and grm is not None and (not singleton or ibd_working_se or ibd_working_weights):
        if isinstance(grm, CertifiedKinship):
            if ibd_working_weights or ibd_working_se:
                checked_model = grm.fitted(ids, families, x, y)
                subkin = checked_model[0].kinship
            else:
                subkin = grm.principal(ids)
        else:
            kin, lookup = grm
            missing = [str(i) for i in ids if i not in lookup]
            if missing:
                raise ValueError(f"Observed GRM lacks {len(missing)} eligible offspring, including {missing[0]}")
            index = np.array([lookup[i] for i in ids])
            subkin = kin[index][:, index]
    if not singleton and (grm is not None or reduced is not None):
        from .contrast import extend_gram, fit_contrast
        if reduced is not None:
            contrast = reduced.contrast
        else:
            if len(si):
                observed = np.asarray(subkin[si, sj]).ravel()
                # The GRM and segregation scores must describe the same observed
                # tracts and callable map. Compare each measured full-sibling dyad.
                mapper = {person: k for k, person in enumerate(ids)}
                loc = np.array([mapper.get(person, -1) for person in edges["ids"]])
                left, right, raw, minus = edges["sib"].T
                keep = (loc[left.astype(int)] >= 0) & (loc[right.astype(int)] >= 0)
                self_adjustment = (subkin.diagonal()[si] + subkin.diagonal()[sj]) / 2 - 1
                if not (np.allclose(observed, raw[keep], atol=2e-6, rtol=0)
                        and np.allclose(observed-self_adjustment, minus[keep], atol=2e-6, rtol=0)):
                    raise ValueError("Sibling IBD or autozygosity disagrees between the GRM and SQLite design")
            combinations = None
            if origin_resolved and "origin_edges" not in edges:
                combinations = pooled_origin_combinations(labels, origin_stages)
            if origin_solver and lanczos is not None:
                from .contrast import fit_origin_contrast
                contrast, notes["contrast_solver"] = fit_origin_contrast(
                    subkin, families, e, x, scored, combinations, lanczos, **dense_options)
            else:
                contrast = fit_contrast(
                    subkin, families, e, x, scored, combinations,
                    accelerated=origin_resolved or ibd_working_weights,
                    retain_influence=ibd_working_se or ibd_working_weights or native_anchor or blocks is not None,
                    fixed_pilot=anchor_pilot, **dense_options)
        if contrast is None:
            notes["contrast_reml"] = "Insufficient variable IBD after sibling and covariate projection"
        else:
            if reduced is None:
                contrast.setdefault("method", "exact")
                notes.setdefault("contrast_solver", dict(used="exact", reason="explicit_score_matrices"))
            if native_anchor:
                fixed_contrast = contrast["influence"]
            elif return_fixed_anchor:
                pilot_contrast = contrast.pop("fixed_pilot")
                fixed_gram = extend_gram(fixed_gram, pilot_contrast)
                fixed_contrast = pilot_contrast["influence"]
                dense_fixed_contrast = pilot_contrast.get("dense_operator")
            g = extend_gram(g, contrast)
            group["joint12"].append(len(labels))
            values = np.r_[values, contrast["a"] / vp]
            pilot_values = np.r_[pilot_values, contrast["a"] / vp]
            labels.append("contrast_reml")
            response = np.r_[response, 1.]
            notes["contrast_reml"] = {k: v for k, v in contrast.items() if k not in ("traces", "trace_self", "influence")}
    reduced_groups = set()
    strategy = "available_scores"
    if singleton:
        # Among two complete trios Q_TT=R-C+B. Its residual on B and C
        # equals the original partial RDR residual. Including both raw forms
        # allowed near-cancelling weights to magnify parental/environmental terms.
        # The prespecified single-child estimate uses each duo contrast plus
        # the complete-trio working likelihood. Its variance uses these scores.
        group["joint12_raw"] = group["joint12"]
        trio_component = "rdr_fisher" if "rdr_fisher" in labels else "trio_rdr"
        chosen = {"duo_duo", "duo_trio", trio_component}
        group["joint12"] = [j for j,name in enumerate(labels) if name in chosen]
        if not group["joint12"] and not origin_resolved:
            raise ValueError("No informative duo contrast or adjusted complete-trio component")
        group["joint12_four"] = [j for j,name in enumerate(labels)
                                 if name in chosen | {"trio_rdr", "rdr_fisher"}]
        reduced_groups = {"joint12", "joint12_four"}
        strategy = "singleton_duos_and_adjusted_trios"
    elif joint12:
        full = group["joint12"]
        if {"trio_trio", ADJUSTED_TT}.intersection(labels) and len(full) > 1:
            group["joint12_no_raw_tt"] = [j for j in full if labels[j] not in {"trio_trio", ADJUSTED_TT}]
        if guarded:
            group["joint12"] = [j for j in full if labels[j] != "trio_trio"]
            if {"trio_rdr", "rdr_fisher"}.intersection(labels):
                strategy = "adjusted_rdr_without_extra_trio_score"
            elif "trio_trio" in labels:
                strategy = "no_informative_adjusted_trio_score"
            if not group["joint12"] and not origin_resolved:
                raise ValueError("No informative scores remain after excluding raw between-trio sharing")
        elif trio_score == "raw":
            strategy = "legacy_raw_between_trios"
    if origin_resolved:
        if not joint12:
            raise ValueError("Origin-resolved weighting is available in joint12")
        primary = group["joint12"]
        # The singleton design retains the adjusted trio moment and the two
        # duo channels. It excludes the raw trio–trio moment in both fits.
        split_channels = {"duo_duo", "duo_trio"} if singleton else set(BASIC[1:7])
        if guarded:
            split_channels.discard("trio_trio")
        origin_subset = [j for j, label in enumerate(labels) if ":" in label and label.split(":")[0] in split_channels]
        keep_primary = [j for j in primary if labels[j] not in BASIC[1:7]]
        group["joint12_origin"] = keep_primary + origin_subset
        if not group["joint12_origin"] or not np.any(response[group["joint12_origin"]]):
            raise ValueError("No informative response in the origin-resolved joint estimator")
    if sibling_only:
        # Select only after forming the complete score bank and the ordinary
        # squared-difference pilot. The sharing test still needs the bank.
        selected = ("within_sum", "contrast_reml")
        missing = [k for k in selected if k not in labels]
        if missing:
            notes["sibling_fallback"] = "unavailable " + ", ".join(missing)
            sibling_only = False
        else:
            group["joint12"] = [labels.index(k) for k in selected]
            strategy = "sibling_sum_and_contrast"
    if use_nine:
        # Keep the difference for the pilot and the sharing test, and the
        # partial regression for the trio comparator. Retain the sum in the pool.
        for key in ("joint12", "joint12_no_raw_tt"):
            if key in group:
                group[key] = [j for j in group[key] if labels[j] not in {"trio_rdr", "within"}]
    if converged_components and not (use_nine or converge_trio):
        sibling_he = {"within", "within_sum"}
        for base in ("existing", "joint12", "joint12_origin"):
            if base not in group:
                continue
            omit = [("_no_sibling_he", sibling_he),
                    ("_no_simple_he", sibling_he | {"trio_rdr"})]
            if converged_kernels and "rdr_fisher" in component_fits:
                omit.append(("_no_trio_he", {"trio_rdr"}))
            for suffix, remove in omit:
                if any(labels[j] in remove for j in group[base]):
                    group[base + suffix] = [j for j in group[base] if labels[j] not in remove]
    estimates={}
    pilots={}
    origin_weight_diagnostics = {}
    totals=(1-rho)**2*g[0]+2*rho*(1-rho)*g[1]+rho**2*g[2]
    if ibd_working_weights:
        from .working_ibd import IBDCovariance
        from .ibd_weights import bank_traces, fit_weights
        if checked_model is None:
            covariance_model = IBDCovariance(subkin, families, x)
            theta = covariance_model.fit(y)
            covariance_model.ensure_psd(theta)
        else:
            covariance_model, theta = checked_model
        all_scores = scored if contrast is None else [*scored, contrast["influence"]]
        traces, samples, method = bank_traces(covariance_model, theta, all_scores, g, ibd_se_probes, ibd_se_seed,
                                               **dense_options)
        details = dict(**covariance_model.metadata(theta), **method, fits={},
                       component_linearization="expected Fisher at converged REML fits",
                       fixed_effects=x.shape[1], denominator="full-roster residual variance",
                       trace_labels=[*labels, "phenotype_variance"], trace_gram=traces.tolist())
        notes["ibd_working_weights"] = details
    for name,ix in group.items():
        if not ix:continue
        pilot = float(np.clip(np.median(pilot_values[ix]), 0, 1)) if name in reduced_groups else h0
        if name == "joint12_origin":
            pilot = pilots.get("joint12", h0)
        if name.endswith(("_no_simple_he", "_no_sibling_he", "_no_trio_he")):
            pilot = pilots[name.rsplit("_no_", 1)[0]]
        pilots[name] = pilot
        try:
            if ibd_working_weights:
                w, h, work_se, info = fit_weights(traces, samples, values, ix, pilot, response, vp)
                details["fits"][name] = info
                if name == "joint12_origin":
                    origin_weight_diagnostics.update(info)
            else:
                w=weighting(g,rho,pilot,ix,response=response if name.startswith("joint12_origin") else None,
                            diagnostics=origin_weight_diagnostics if name == "joint12_origin" else None)
            if not np.isfinite(w).all():
                raise ValueError("Nonfinite working weights")
        except (ValueError, LinAlgError) as err:
            if singleton and name not in {"joint12", "joint12_origin"}:
                notes[name]=str(err)
                continue
            raise
        if not ibd_working_weights:
            h=float(w@values[ix])
            extended=np.zeros(len(labels)+1); extended[ix]=w;extended[-1]=-h
            work_se=float(np.sqrt(max(0,2*extended@totals@extended)))
        estimates[name]=dict(h2=h,additive_variance=h*vp,working_se=work_se,weights=dict(zip([labels[k] for k in ix],w.tolist())))
        if ibd_working_weights:
            estimates[name]["ibd_working_se"] = work_se
            estimates[name]["ibd_working_se_mcse"] = info["numerical_se_mcse"]
        if converged_components:
            estimates[name]["one_step_h2_at_same_weights"] = float(w @ pilot_values[ix])
        if name.startswith("joint12_origin"):
            estimates[name]["response_weights"] = dict(zip([labels[k] for k in ix], (w*response[ix]).tolist()))
    if primary_origin:
        # All downstream consumers (including the sharing comparison and
        # covariance export) read joint12. Retain the pooled comparator.
        if "joint12" in estimates:
            estimates["joint12_pooled"] = estimates["joint12"]
            pilots["joint12_pooled"] = pilots["joint12"]
        estimates["joint12"] = estimates["joint12_origin"].copy()
        pilots["joint12"] = pilots["joint12_origin"]
        group["joint12"] = group["joint12_origin"]
    if he_reml_comparisons or he_reml_fixed is not None:
        from .he_reml import comparisons
        extra, notes["he_reml_comparisons"] = comparisons(
            labels, values, pilot_values, traces, samples, response, h0, vp,
            he_reml_comparisons, he_reml_fixed)
        estimates.update(extra)
    if origin_resolved:
        notes["origin_resolved"] = dict(
            grouping="same type: PP, mixed=PM+MP, MM; different types: PP, PM, MP, MM; U separate",
            response=dict(zip(labels, response.tolist())), stages=origin_stages,
            normalization="raw origin score q_o / sqrt(sum(q_o**2)); legacy scores have unit response",
            working_covariance=origin_weight_diagnostics,
            weights_times_response=estimates["joint12_origin"]["response_weights"])
    if converged_components:
        notes["converged_components"]["one_step_h2_at_same_weights"] = {
            name: v["one_step_h2_at_same_weights"] for name, v in estimates.items()}
    if ibd_working_se and not ibd_working_weights:
        from .working_ibd import IBDCovariance, RatioInfluence, model_se
        if checked_model is None:
            covariance_model = IBDCovariance(subkin, families, x)
            theta = covariance_model.fit(y)
            covariance_model.ensure_psd(theta)
        else:
            covariance_model, theta = checked_model
        details = covariance_model.metadata(theta)
        details["fits"] = {}
        for name in ("joint12","joint12_origin"):
            if name not in estimates:
                continue
            fitted = estimates[name]
            coefficients = fitted["weights"]
            influence = RatioInfluence(covariance_model,scored,
                [coefficients.get(label,0.) for label in labels[:len(scored)]],
                fitted["h2"],contrast.get("influence") if contrast is not None else None,
                coefficients.get("contrast_reml",0.))
            info = model_se(covariance_model,theta,influence,vp,ibd_se_probes,ibd_se_seed)
            info["point_h2"] = fitted["h2"]
            if converged_kernels:
                info["component_linearization"] = "expected Fisher at converged REML fits"
            else:
                info["component_linearization"] = ("pilot_fisher_operators_at_converged_component_points"
                                                   if converged_components else "pilot_fisher_operators")
            details["fits"][name] = info
            fitted["ibd_working_se"] = info["se"]
            fitted["ibd_working_se_mcse"] = info["numerical_se_mcse"]
        notes["ibd_working_covariance"] = details
    diagnostics = dict(people=n,sibling_pairs=len(si),reference_variance=vp,rho=rho,h_pilot=h0,
                          components=dict(zip(labels,values.tolist())),derivatives=dict(zip(BASIC,den.tolist())),
                          duo_trio_first_stage=duo_trio_stage,
                          pair_counts=dict(zip(BASIC,counts.tolist())),unavailable=[nm for nm in (NAMES + (['contrast_reml'] if joint12 else [])) if nm not in labels],
                          working_component_diagnostics=notes,working_pilots=pilots,
                          joint12_strategy=strategy if joint12 else None)
    if joint12 and "joint12" in estimates:
        if sibling_only:
            estimator = "sibling_only"
        elif primary_origin:
            estimator = "origin_resolved"
        elif converge_trio:
            estimator = "trio_converged"
        elif use_nine:
            estimator = "converged9"
        elif ibd_working_weights:
            estimator = "ibd_working_weights"
        elif converged_kernels:
            estimator = "converged_kernels"
        elif converged_components:
            estimator = "converged_components"
        else:
            estimator = "one_step"
        diagnostics["joint12_estimator"] = estimator
        diagnostics["joint12_component_count"] = len(group["joint12"])
        from .sharing import sharing_diagnostics, MEASURED
        sharing_gram = traces / vp**2 if ibd_working_weights else totals
        model = "fitted_ibd" if ibd_working_weights else "sibship"
        test, summary, reason = sharing_diagnostics(
            labels, values, sharing_gram, h0, estimates["joint12"], model, addition, rho, vp, den)
        diagnostics["sharing_test"] = test
        diagnostics["component_summary"] = summary
        if "measured_siblings_h2" in test:
            diagnostics["components"][MEASURED] = test["measured_siblings_h2"]
            diagnostics["derivatives"][MEASURED] = addition.denominator
        elif sibling_differences:
            notes["sibling_differences"] = dict(used=False, reason=comparison_skip or reason)
    if DISJOINT in labels:
        diagnostics["pair_counts"][DISJOINT] = notes["sharing_trios"]["pairs"]
        diagnostics["derivatives"][DISJOINT] = notes["sharing_trios"]["sum_squares"]
    if ADJUSTED_TT in labels:
        diagnostics["pair_counts"][ADJUSTED_TT] = notes["between_trios"]["pairs"]
        diagnostics["derivatives"][ADJUSTED_TT] = notes["between_trios"]["sum_squares"]
    if sibling_only:
        # The comparator includes the difference regression and whole-sibship
        # step. Comparing only the intersection would silently change it to 7.
        diagnostics["working_information"] = dict(
            available=False, reason="The sibling comparator is not nested in the sum and contrast fit")
    elif (joint12 and not singleton and not primary_origin and not ibd_working_weights and (use_nine or not converged_components)
            and group.get("existing") and group.get("joint12")):
        from .information import describe
        nested = [j for j in group["existing"] if j in group["joint12"]]
        info = describe(totals,h0,labels,nested,group["joint12"])
        info["baseline_components"] = [labels[j] for j in nested]
        diagnostics["working_information"] = info
    if return_fixed_anchor:
        from snipar.rdr_snp_ibd import fixed_operator
        indices = group["joint12"]
        if native_anchor:
            # Condition on the estimated working weights for the marker fit.
            # Retain the slope evaluated at the contrast REML solution.
            coefficients = estimates["joint12"]["weights"].copy()
        else:
            weights = weighting(fixed_gram, .2, .4, indices)
            coefficients = dict(zip((labels[i] for i in indices), weights))
        if matrix_free_anchor:
            from snipar.rdr_snp_action import ProjectedScore
            diagnostics["fixed_anchor"] = ProjectedScore(edges, ids, x, scored, labels, coefficients,
                                                        den, g if native_anchor else fixed_gram,
                                                        fixed_contrast, grm)
        elif reduced is not None:
            from .stream import combine_anchor
            out = combine_anchor(reduced.packed, coefficients, den, fixed_contrast)
            diagnostics["fixed_anchor"] = fixed_operator(x, labels, scored, coefficients,
                                                        fixed_contrast, weighted=out)
        else:
            diagnostics["fixed_anchor"] = fixed_operator(x, labels, scored, coefficients, fixed_contrast,
                                                        dense_operator=dense_fixed_contrast)
        diagnostics["fixed_weights"] = coefficients
    if blocks is not None:
        # The pair order is preserved by bank() after matching the measured roster.
        present = np.isin(edges["ids"], ids)
        sibling = edges["sib"]
        keep = present[sibling[:,0].astype(int)] & present[sibling[:,1].astype(int)]
        if reduced is None:
            blocks.collect_explicit(scored,x,contrast["influence"] if contrast is not None else None)
        diagnostics["liability"] = blocks.summarize(
            binary_outcome,families,e/np.sqrt(vp),sibling[keep,2],rho,labels,estimates,
            gaussian=not ibd_working_weights)
        test = diagnostics.get("sharing_test", {})
        if test.get("weights"):
            try:
                if not ibd_working_weights and "between" in test["weights"]:
                    blocks.collect_pairs(labels,scored,den,test["weights"]["between"])
                test["liability"] = blocks.sharing(
                    test, diagnostics["liability"], families, e/np.sqrt(vp), sibling[keep,2],
                    rho, labels, gaussian=not ibd_working_weights)
            except (ArithmeticError, ValueError, LinAlgError) as err:
                test["liability_warning"] = str(err)
    return estimates, diagnostics


def jackknife_groups(blocks,requested):
    names, inv, counts=np.unique(blocks,return_inverse=True,return_counts=True)
    k=min(requested,len(names))
    if k<3: return None
    totals=np.zeros(k,int); groups=np.empty(len(names),int)
    # Allocate whole dependency blocks, balancing the number of measured offspring.
    for j in np.argsort(-counts,kind='stable'):
        a=int(totals.argmin()); groups[j]=a;totals[a]+=counts[j]
    return groups[inv]


def main(argv=None, joint12=False):
    from snipar import rdr_liability
    p=argparse.ArgumentParser(description=__doc__)
    rdr_liability.add_arguments(p)
    for key in ("design", "out"):
        p.add_argument("--"+key, required=True, type=Path)
    p.add_argument("--phenotypes", "--phenofile", required=True, type=Path)
    if joint12:
        p.add_argument('--grm', type=Path, help='External diploid IBD. Pooled joint12 reads observed IBD directly from a current design built with --hbd.')
        p.add_argument('--grm-ids', type=Path, help='Aligned ID .npy for an external SciPy sparse NPZ')
        trio_method = p.add_mutually_exclusive_group()
        trio_method.add_argument('--trio-solver', choices=('auto', 'dense', 'reference'), default='auto',
                                 help='Split disconnected complete-trio covariance blocks automatically. '
                                      'Dense and reference use a single block, with or without factor reuse.')
        trio_method.add_argument('--dense-trio-reml', action='store_true',
                       help='Reuse the complete-trio covariance factorization and Fisher information '
                            'when fitting converged components or fitted IBD weights.')
        p.add_argument('--converged-components', action='store_true',
                       help='Fit whole-sibship and complete-trio components by separate iterated REML. '
                            'Working weights and working SEs still use their pilot Fisher kernels.')
        kernel_method = p.add_mutually_exclusive_group()
        kernel_method.add_argument('--one-step', action='store_true',
                       help='Disable automatic family-composition selection. Keep all five eligible '
                            'scores in sibling-only samples. Take one '
                            'whole-sibship and one trio Fisher step and converge sibling-contrast REML.')
        kernel_method.add_argument('--converged-nine', action='store_true',
                       help='Mixed-family sensitivity analysis. Fit all three likelihoods to convergence, '
                            'recalculate weights and omit the squared-difference and partial trio '
                            'regressions from the pool. Check joint12_estimator for fallback.')
        kernel_method.add_argument('--converged-kernels', action='store_true',
                       help='Converge both likelihoods with fitted Fisher kernels but retain all '
                            'eleven scores when available, including the trio and sibling difference regressions.')
        kernel_method.add_argument('--ibd-working-weights', action='store_true',
                       help='Fit IBD + sibship + residual covariance and use it to weight all available scores '
                            'and their common phenotype denominator. Evaluates REML score kernels at convergence. '
                            'Requires --grm. Refits weights for every delete group.')
        p.add_argument('--he-reml-comparisons', action='store_true',
                       help='Add converged sibling and sibling/trio estimates with three one-parent HE '
                            'scores or all six direct between-family scores. Requires --ibd-working-weights.')
        p.add_argument('--he-reml-fixed-weights', type=Path, metavar='JSON',
                       help='Evaluate externally supplied signed weights for named HE/REML comparisons '
                            'on the full roster and every deletion. Requires --ibd-working-weights.')
        p.add_argument('--ibd-working-se', action='store_true',
                       help='Also report model-based SEs from fitted genome-wide diploid IBD, shared sibship and residual covariance.')
        p.add_argument('--interval-se', choices=('working', 'jackknife'), default='working',
                       help='SE for the reported interval (default: working). Request jackknife intervals with at least three groups.')
        p.add_argument('--sibling-differences', action=argparse.BooleanOptionalAction, default=None,
                       help='Compare measured sibling differences across families in the sharing test. '
                            'Automatic for quantitative traits with sibship weights. '
                            'Use --no-sibling-differences to reproduce the original comparison.')
        p.add_argument('--materialize-scores', action='store_true',
                       help='Use explicit sparse score matrices and --grm for a numerical comparison. '
                            'By default pooled joint12 streams family pairs from the design.')
        solver = p.add_mutually_exclusive_group()
        solver.add_argument('--contrast-solver', choices=('auto', 'exact', 'lanczos'), default='auto',
                            help='Automatically choose exact diagonalization or controlled Lanczos for '
                                 'pooled streaming and quantitative origin fits with sibship weights. '
                                 'Other designs use exact calculations.')
        solver.add_argument('--contrast-lanczos', dest='contrast_solver', action='store_const',
                            const='lanczos', help='Alias for --contrast-solver lanczos.')
        p.add_argument('--contrast-depth', type=int, help='Lanczos steps (default 16, minimum 8)')
        p.add_argument('--contrast-probes', type=int, help='Lanczos probes (default 64, minimum 16)')
        p.add_argument('--contrast-seed', type=int, help='Lanczos random seed (default 781)')
        p.add_argument('--compressed-working-gram', action=argparse.BooleanOptionalAction,
                       help='Automatic for large or origin-resolved explicit score banks. Streaming '
                            'already uses low-rank projection.')
        p.add_argument('--dense-ibd-budget-mib', type=int,
                       help='Maximum extra MiB for optional dense sibling-contrast and IBD score traces '
                            'shared across refits (automatic up to 2048, zero disables).')
        p.add_argument('--ibd-psd-budget-mib', type=int,
                       help='Maximum MiB for one dense Cholesky array to certify the measured IBD matrix '
                            'for deletion fits (automatic on dense working models, zero disables).')
        p.add_argument('--ibd-se-probes', type=int, default=128,
                       help='Rademacher probes for the IBD SE trace (at least 16); zero gives an exact trace. Samples up to 384 use exact traces.')
        p.add_argument('--ibd-se-seed', type=int, default=87131, help='Seed for IBD working-SE trace probes.')
        p.add_argument('--origin-resolved', action='store_true',
                       help="Weight PP, mixed and MM for same-type pairs, separating PM from MP for "
                            "different family types. Unresolved sharing is separate. Requires a "
                            "design built with --origin-resolved.")
        p.add_argument('--trio-score', choices=('adjusted', 'omit', 'raw'), default='adjusted',
                       help='Use the adjusted disjoint-trio regression only in the within-versus-between '
                            'test (default). Omit skips it there too. Raw reproduces the historical '
                            'pooled fit, which can be biased in trio-rich samples.')
        p.add_argument('--duo-trio-denominator', choices=('qr', 'q2'), default='qr',
                       help='Duo–trio score only: sum Q*R (qr, default) or sum Q squared (q2). '
                            'For q2, check transmission IBD scale and parent-of-origin calibration.')
    rdr_inputs.add_sample_options(p)
    p.add_argument("--pheno", "--phen", "--trait", dest="trait", default='y')
    p.add_argument("--covariates", nargs='*', default=[])
    p.add_argument('--sib-working',nargs=3,type=float,default=[.4,.1,.5],metavar=('A','HOME','E'))
    p.add_argument('--rdr-working',nargs=4,type=float,default=[.4,0,0,.6],metavar=('R','B','C','I'))
    p.add_argument('--trio-grms',type=Path,help='Observed complete-trio kernels for a previous design cache')
    p.add_argument('--jackknife-groups', type=int,
                   help='Balanced groups of dependence blocks (default: 0 for joint12 working intervals, '
                        '12 for jackknife intervals or the joint command). Zero skips deletion refits.')
    p.add_argument('--save-jackknife-components', action='store_true',
                   help='Save component h2, fitted weights, roster size and phenotype variance for each deletion in QC.')
    p.add_argument('--fit-checkpoints', type=Path, metavar='DIR',
                   help='Resume successful full and delete-group fits from a content-checked directory.')
    p.add_argument('--jackknife-workers', type=int,
                   help='Maximum concurrent delete-group refits (automatic from CPU, memory and group count).')
    p.add_argument('--jackknife-memory-gib', type=float,
                   help='Optional total process memory allowance in GiB for choosing delete-group concurrency.')
    if joint12:
        from .. import rdr_axc, rdr_ancestry
        rdr_axc.arguments(p.add_argument_group("Exploratory moderation of genetic effects"))
        rdr_ancestry.arguments(p.add_argument_group("Population heritability from observed ancestry contrasts"))
    args=rdr_inputs.resolve_columns(p.parse_args(argv))
    ancestry_path = (args.ancestry_proportions or args.pc_scores) if joint12 else None
    if joint12 and args.min_pc_coverage is not None:
        if not args.pc_scores or not 0 < args.min_pc_coverage <= 1:
            p.error("--min-pc-coverage requires --pc-scores and a fraction in (0, 1]")
    if joint12 and not ancestry_path and (args.ancestry_baseline or args.ancestry_pedigree
                                          or args.ancestry_groups):
        p.error("Specify --ancestry-proportions or --pc-scores to use ancestry options")
    if ancestry_path and (args.converged_components or args.converged_kernels or args.ibd_working_weights or args.ibd_working_se
                          or args.origin_resolved or args.materialize_scores or args.contrast_solver == "lanczos"):
        p.error("Ancestry adjustment requires streamed pooled joint12 with the automatic or exact solver")
    if ancestry_path and args.fit_checkpoints:
        p.error("Run ancestry adjustment without --fit-checkpoints to evaluate the fitted kernel")
    if joint12:
        try:
            rdr_axc.validate(args)
        except ValueError as err:
            p.error(str(err))
    interval_method = getattr(args, 'interval_se', 'jackknife')
    if args.jackknife_groups is None:
        args.jackknife_groups = 0 if interval_method == 'working' else 12
    if joint12 and interval_method == 'jackknife' and not args.jackknife_groups:
        p.error("--interval-se jackknife requires at least three jackknife groups")
    if (getattr(args, "dense_ibd_budget_mib", None) or 0) < 0:
        p.error("--dense-ibd-budget-mib must be nonnegative")
    if (getattr(args, "ibd_psd_budget_mib", None) or 0) < 0:
        p.error("--ibd-psd-budget-mib must be nonnegative")
    if getattr(args, "ibd_psd_budget_mib", 0) and not (args.ibd_working_se or args.ibd_working_weights):
        p.error("--ibd-psd-budget-mib requires --ibd-working-weights or --ibd-working-se")
    if args.jackknife_groups in (1,2) or args.jackknife_groups<0:p.error("--jackknife-groups must be zero or at least 3")
    if args.jackknife_workers is None:
        args.jackknife_workers = 1 if args.jackknife_groups < 6 else min(8, resources.available_cpus())
    if args.jackknife_workers < 1:
        p.error("--jackknife-workers must be positive")
    if args.jackknife_memory_gib is not None and not (0 < args.jackknife_memory_gib < np.inf):
        p.error("--jackknife-memory-gib must be finite and positive")
    if getattr(args,"ibd_working_se",False) or getattr(args,"ibd_working_weights",False):
        if args.grm is None:
            p.error("IBD working weights and SEs require the observed --grm")
        if args.ibd_se_probes < 0 or 0 < args.ibd_se_probes < 16:
            p.error("--ibd-se-probes must be zero or at least 16")
        if args.ibd_se_seed < 0:
            p.error("--ibd-se-seed must be nonnegative")
    checkpoints = None
    optional_fit = {}
    if joint12:
        if args.converged_nine:
            if args.converged_components or args.origin_resolved or args.trio_score == "raw":
                p.error("--converged-nine requires pooled IBD without --converged-components, "
                        "--origin-resolved or --trio-score raw")
            optional_fit["converged_nine"] = True
        if args.one_step:
            if args.converged_components or args.dense_trio_reml:
                p.error("--one-step cannot be used with iterated REML options")
            optional_fit["one_step"] = True
        if args.converged_kernels:
            optional_fit["converged_kernels"] = True
        options = {k: getattr(args, "contrast_"+k) for k in ("depth", "probes", "seed")
                   if getattr(args, "contrast_"+k) is not None}
        if args.contrast_solver == "lanczos":
            if args.materialize_scores or args.ibd_working_se or args.ibd_working_weights:
                p.error("--contrast-solver lanczos requires streamed joint12 or quantitative origin scores with the sibship working model")
            from .lanczos import Settings
            try:
                optional_fit["lanczos"] = Settings(**options)
            except ValueError as error:
                p.error(str(error))
        elif options:
            p.error("Use --contrast-solver lanczos with --contrast-depth, --contrast-probes or --contrast-seed")
        elif args.contrast_solver == "exact":
            optional_fit["lanczos"] = None
    if getattr(args, "trio_score", "adjusted") != "adjusted":
        optional_fit["trio_score"] = args.trio_score
        if args.trio_score == "raw":
            print("Warning: the legacy raw trio score may amplify parental covariance. "
                  "Use the adjusted default for inference.", file=sys.stderr)
    if getattr(args, "trio_solver", "auto") != "auto":
        optional_fit["trio_solver"] = args.trio_solver
    if getattr(args, "dense_trio_reml", False):
        optional_fit["dense_trio_reml"] = True
    if getattr(args, "compressed_working_gram", None) is not None:
        optional_fit["compressed_working_gram"] = args.compressed_working_gram
    if getattr(args, "dense_ibd_budget_mib", None) is not None:
        optional_fit["dense_budget_bytes"] = args.dense_ibd_budget_mib * 1024**2
    if getattr(args, "he_reml_comparisons", False) or getattr(args, "he_reml_fixed_weights", None):
        if not args.ibd_working_weights:
            p.error("HE/REML comparisons require --ibd-working-weights")
        optional_fit["he_reml_comparisons"] = args.he_reml_comparisons
        if args.he_reml_fixed_weights:
            from .he_reml import read_fixed
            try:
                optional_fit["he_reml_fixed"] = read_fixed(args.he_reml_fixed_weights, args.duo_trio_denominator)
            except (ValueError, OSError, OverflowError) as error:
                p.error(str(error))
    des=load_design(args.design,memory=False)
    if des.metadata.get("copy_reference") and getattr(args, "duo_trio_denominator", "qr") == "q2":
        raise ValueError("Use --duo-trio-denominator qr with a recovered-copy design. "
                         "Linkage can change the response of this score.")
    grm = None
    if joint12 and args.grm is not None:
        from snipar.rdr_reml_grm import load, validate_sibling_source
        validate_sibling_source(args.grm, args.grm_ids, des.metadata)
        kin, kin_ids = load(args.grm, args.grm_ids)
        grm = (kin, {key: i for i, key in enumerate(kin_ids)})
    yy,xx=phenotypes(des,args.phenotypes,args.trait,args.covariates, **rdr_inputs.sample_options(args))
    valid=np.isfinite(yy)&np.isfinite(xx).all(axis=1)
    ids=np.asarray(des.ids)[valid]; y=yy[valid]; x=xx[valid]
    trio=read_trios(args.trio_grms,des)
    try:
        binary, binary_counts = rdr_liability.single(args,y,x)
    except (ValueError, OSError, csv.Error) as exc:
        p.error(str(exc))
    auto_origin = False
    if joint12:
        from . import policy
        route = policy.choose(args, des, valid, trio, binary=bool(binary_counts) or binary is not None)
        if route["selected"] == "trio_rich":
            optional_fit["converge_trio"] = True
        elif route["selected"] == "sibling_only":
            optional_fit["sibling_only"] = True
        auto_origin = route["selected"] == "origin"
    stream = joint12 and not (args.materialize_scores or args.origin_resolved or
                              args.ibd_working_se or args.ibd_working_weights)
    # Decide from measured pairs before materializing the ordinary pair table.
    origins = None
    if auto_origin:
        try:
            origins = read_origin_edges(args.design, des)
            if not policy.informative(origins, valid):
                route.update(selected="standard", reason="fewer than two resolved directions in DD or DT")
                origins = None
        except MemoryError:
            origins = None
            route.update(selected="standard", reason="origin columns exceeded available memory")
        auto_origin = origins is not None
    data,fam=read_edges(args.design,des,stream=stream and not auto_origin)
    fam=fam[valid]
    if auto_origin:
        data["origin_edges"] = origins
        optional_fit["primary_origin"] = True
    elif getattr(args, "origin_resolved", False):
        data["origin_edges"] = read_origin_edges(args.design, des)
    if (grm is None and "origin_edges" in data and not data["singleton_parent_design"]
            and des.metadata.get("sibling_contrast_cache") == 1):
        from .stream import sibling_kinship
        grm = sibling_kinship(args.design, des, data, valid)
        route["sibling_source"] = "design"
    if args.fit_checkpoints is not None:
        from .fit_checkpoint import FitCheckpoints
        if joint12:
            args.composition_method = route["selected"]
        checkpoints = FitCheckpoints(args, joint12)
    certificate_mib = getattr(args, "ibd_psd_budget_mib", None)
    if (certificate_mib is None and getattr(args, "ibd_working_weights", False)
            and args.jackknife_groups >= 3 and 8 * kin.nnz >= kin.shape[0]**2):
        certificate_mib = min(512, resources.get_memory_budget() // (4 * 2**20))
    certificate_requested = bool(certificate_mib)
    if certificate_requested:
        certified = CertifiedKinship.prepare(*grm, ids, certificate_mib*1024**2)
        if certified is not None:
            grm = certified
            del kin
    use_measured = joint12 and not binary_counts and not args.ibd_working_weights
    if ancestry_path:
        from ..rdr_ancestry_input import read_groups, read_scores
        if binary_counts or rdr_liability.raw_binary(y) or rdr_liability.scale_info(args.phenotypes):
            p.error("Use a quantitative phenotype retaining its population differences before ancestry standardization")
        try:
            scores = read_scores(ancestry_path, ids, fam, args.ancestry_baseline,
                                 args.ancestry_pedigree, pcs=args.pc_scores is not None, design=args.design,
                                 min_pc_coverage=args.min_pc_coverage)
            if args.ancestry_groups:
                scores['group_codes'] = read_groups(args.ancestry_groups, ids)
        except (ValueError, OSError, csv.Error) as error:
            p.error(str(error))
    if joint12 and args.sibling_differences is True and not use_measured:
        p.error("--sibling-differences requires a quantitative trait and sibship working weights")
    def run(mask, full=False):
        anchor = bool(full and ancestry_path)
        extra = dict(return_fixed_anchor=True, native_anchor=True, matrix_free_anchor=True) if anchor else {}
        fitted, details = estimate(args.design,data,fam[mask],trio,ids[mask],y[mask],x[mask],args.sib_working,args.rdr_working,
                        grm,joint12=joint12,duo_trio_denominator=getattr(args, "duo_trio_denominator", "qr"),
                        origin_resolved=auto_origin or getattr(args,"origin_resolved",False),
                        converged_components=getattr(args,"converged_components",False),
                        ibd_working_weights=getattr(args,"ibd_working_weights",False),
                        ibd_working_se=full and getattr(args,"ibd_working_se",False),
                        ibd_se_probes=getattr(args,"ibd_se_probes",128),ibd_se_seed=getattr(args,"ibd_se_seed",87131),
                        binary_outcome=binary if full else None,
                        sibling_differences=bool(full and use_measured and args.sibling_differences is not False),
                        **extra, **optional_fit)
        if anchor:
            try:
                details['ancestry'] = rdr_ancestry.from_fit(
                    scores, y, x, fam, np.asarray(des.blocks)[valid], fitted['joint12'], details)
            except (ValueError, LinAlgError) as error:
                p.error(str(error))
        return fitted, details
    def roster_fit(name, mask, full=False):
        if checkpoints is None:
            return run(mask, full)
        return checkpoints.fit(name, lambda: run(mask, full))

    result,qc=roster_fit("full", np.ones(len(y),bool), full=True)
    qc.update(trait=args.trait, covariates=args.covariates)
    if joint12:
        qc["composition_policy"] = route
        failure = qc["working_component_diagnostics"].get("trio_fallback")
        if failure:
            optional_fit.pop("converge_trio", None)
            route.update(selected="standard", reason=f"trio REML unavailable ({failure})")
        sibling_failure = qc["working_component_diagnostics"].get("sibling_fallback")
        if sibling_failure:
            optional_fit.pop("sibling_only", None)
            route.update(selected="standard", reason=f"Sibling-only fit unavailable ({sibling_failure})")
        if route["selected"] == "standard" and (
            failure or sibling_failure or route.get("duo_fraction", 0) >= policy.DUO_THRESHOLD
            or route.get("trio_fraction", 0) >= policy.TRIO_THRESHOLD
        ):
            print(f"Warning: {route['reason']}. Using the pooled one-step estimator.", file=sys.stderr)
    fallback = qc["working_component_diagnostics"].get("converged9_fallback")
    if fallback:
        print(f"Warning: mixed-family REML unavailable ({fallback}). Using the one-step pool.", file=sys.stderr)
    if qc.get("joint12_estimator") == "one_step":
        # In particular, a numerically reduced full fit must not silently
        # switch back to the nine-score estimator on a deletion.
        if optional_fit.pop("converged_nine", False) and not fallback:
            print("Warning: --converged-nine requires informative sibships and complete trios. "
                  "Using the design-specific one-step pool.", file=sys.stderr)
        optional_fit["one_step"] = True
    if binary_counts:
        qc["binary_outcome"] = binary_counts
    if "parent_modes" in data:
        modes = data["parent_modes"][valid]
        qc["measured_by_typed_parents"] = {
            str(k): {"offspring": int((modes == mode).sum()),
                     "nuclear_families": len(set(fam[modes == mode]))}
            for k, mode in enumerate(("sib", "duo", "trio"))
        } if all(mode is not None for mode in modes) else None
    if certificate_requested:
        qc['ibd_psd_check'] = (dict(method='principal_cholesky', people=len(ids), lower_bound=grm.lower_bound)
                               if isinstance(grm, CertifiedKinship) else dict(method='spectral_fallback'))
    qc['working_sib']=args.sib_working;qc['working_rdr']=args.rdr_working
    qc['duo_trio_first_stage']['families_using_partial_origin_in_design'] = des.metadata.get('families_using_partial_origin')
    jk=jackknife_groups(np.asarray(des.blocks)[valid],args.jackknife_groups)
    if jk is not None:
        groups=np.unique(jk);loo={k:[] for k in result}; gaps=[]
        full_components = qc["working_component_diagnostics"].get("converged_components", {}).get("fits", {})
        if args.save_jackknife_components:
            import hashlib
            assignment = sorted((str(i), int(g)) for i, g in zip(ids, jk, strict=True))
            qc["jackknife_assignment_sha256"] = hashlib.sha256(
                json.dumps(assignment, separators=(",", ":")).encode()).hexdigest()
            qc["jackknife_component_fits"] = []

        def refit(group):
            try:
                reduced,reduced_qc=roster_fit(f"delete-{int(group)}", jk!=group)
                if (qc.get("joint12_estimator") == "sibling_only"
                        and reduced_qc.get("joint12_estimator") != "sibling_only"):
                    raise ValueError("Deleting the group removed a required sibling-only component")
                if full_components:
                    retained = reduced_qc["working_component_diagnostics"].get("converged_components", {}).get("fits", {})
                    if retained.keys() != full_components.keys():
                        raise ValueError("Deleting the group removed a full-sample converged REML component")
            except (ValueError,LinAlgError) as err:
                return group, None, None, str(err)
            details = None
            if args.save_jackknife_components:
                details = dict(group=int(group), n=reduced_qc["people"], vp=reduced_qc["reference_variance"],
                               components=reduced_qc["components"],
                               weights={name: row["weights"] for name, row in reduced.items()})
            return group, reduced, details, None

        workers = worker_count(args.jackknife_workers, len(groups), args.jackknife_memory_gib)
        if args.jackknife_workers > 1:
            print(f"Using {workers} concurrent delete-group refit(s)", file=sys.stderr)
        if workers > 1:
            protect_inputs(data, trio, None if isinstance(grm, CertifiedKinship) else grm)
        for group, reduced, details, error in ordered_refits(refit, groups, workers):
            if args.save_jackknife_components:
                qc["jackknife_component_fits"].append(details if error is None else dict(group=int(group), error=error))
            if error is not None:
                gaps.append(dict(group=int(group), reason=error))
                continue
            for k in loo:
                if (getattr(args, "ibd_working_weights", False) and k in ("joint12", "joint12_origin")
                        and k in reduced and reduced[k]["weights"].keys() != result[k]["weights"].keys()):
                    gaps.append(dict(group=int(group), reason=f"Deleting the group changed the {k} score bank"))
                    continue
                if k.startswith("he_reml_"):
                    audit = qc["working_component_diagnostics"]["he_reml_comparisons"]
                    row = reduced.get(k)
                    audit.setdefault("delete_group_weights", {}).setdefault(str(int(group)), {})[k] = (
                        row["weights"] if row is not None else None)
                    # A missing named score cannot be replaced by a shorter bank.
                    loo[k].append(row["h2"] if row is not None else None)
                elif k in reduced:
                    loo[k].append(reduced[k]['h2'])
                elif (k == "joint12_no_raw_tt" and "joint12" in reduced
                      and not {"trio_trio", ADJUSTED_TT}.intersection(reduced["joint12"]["weights"])):
                    # This deletion removed the entire raw TT channel. Its
                    # usual mixed-design estimate already omits that score.
                    loo[k].append(reduced["joint12"]["h2"])
        qc['jackknife_groups']=len(groups);qc['jackknife_group_sizes']=np.bincount(jk).tolist()
        qc['jackknife_failures']=gaps
        if joint12:
            qc['jackknife_h2']=loo
            for required in ('joint12', 'joint12_origin'):
                if required in loo and len(loo[required]) != len(groups):
                    raise ValueError(f"One or more {required} delete-group refits failed: {gaps}")
        for name,v in loo.items():
            if len(v)==len(groups) and None not in v:
                result[name]['jackknife_se'] = float(np.std(v)*np.sqrt(len(groups)-1))
    else:
        qc['jackknife_groups']=0
        if joint12 and args.jackknife_groups:
            raise ValueError("At least three independent dependency blocks are required for grouped inference")
    if interval_method == 'working' or jk is not None:
        critical = norm.ppf(.975) if interval_method == 'working' else tdist.ppf(.975, len(groups)-1)
        for row in result.values():
            se = row.get(interval_method+'_se')
            if se is not None:
                radius = float(critical)*se
                row.update(interval_method=interval_method, interval_se=se,
                           lower_95=row['h2']-radius, upper_95=row['h2']+radius)
    if checkpoints is not None:
        checkpoints.check_inputs()
    args.out.parent.mkdir(exist_ok=True,parents=True)
    with Path(str(args.out)+'.estimates.tsv').open('w',newline='') as f:
        cols=['method','h2','additive_variance','working_se','jackknife_se','lower_95','upper_95']
        if getattr(args,"ibd_working_se",False) or getattr(args,"ibd_working_weights",False):
            cols.extend(["ibd_working_se","ibd_working_se_mcse"])
        if joint12:
            cols.extend(['interval_method','interval_se'])
        if "liability" in qc:
            cols.extend(["empirical_sibship_se","sample_fraction","population_prevalence",
                         "prevalence_source","sibling_response","liability_response","liability_h2",
                         "liability_se","liability_lower_95","liability_upper_95",
                         "liability_se_method","weak_relationship_h2"])
        out=csv.DictWriter(f,cols,delimiter='\t',lineterminator='\n');out.writeheader()
        for name,row in result.items():out.writerow(dict(method=name,**{k:row.get(k,'') for k in cols[1:]}))
    qc['weights']={k:v['weights'] for k,v in result.items()}
    if joint12:
        qc['interval_method'] = interval_method
        if 'ancestry' in qc:
            rdr_ancestry.write(args.out, args.trait, qc['ancestry'])
            if 'warning' in qc['ancestry']:
                print("Warning: "+qc['ancestry']['warning'], file=sys.stderr)
        if 'sharing_test' in qc:
            from .sharing import write_components, write_summary
            write_summary(args.out, args.trait, qc['sharing_test'])
            write_components(args.out, qc)
    Path(str(args.out)+'.qc.json').write_text(json.dumps(qc,indent=2,allow_nan=False)+'\n')
    if joint12 and (args.moderators or args.parental_pgs):
        try:
            rdr_axc.run(args, des, yy, xx)
        except (ValueError, KeyError, OSError, TypeError, LinAlgError) as exc:
            p.error(f"IBD estimates written. The requested AxC analysis failed. {exc}")
    primary = 'joint12_origin' if getattr(args,'origin_resolved',False) else ('joint12' if joint12 else 'joint')
    print(f"{primary} h2={result[primary]['h2']:.6g}, {len(y)} offspring, {qc['sibling_pairs']} measured sibling pairs")
    if joint12 and qc.get("joint12_estimator") and primary == "joint12":
        print(f"Estimator {qc['joint12_estimator']} ({qc['joint12_component_count']} scores)")
        print("Estimator selection: " + route["reason"])
    if 'ancestry' in qc:
        a = qc['ancestry']
        print(f"Ancestry adjustment h2={a['adjusted']:.6g} (working SE {a['adjusted_se']:.5g}), "
              f"change={a['change']:.6g} (paired SE {a['change_se']:.5g})")

    if "liability" in qc:
        detail = qc["liability"]
        value = result[primary].get("liability_h2")
        if value is None:
            print("Liability conversion unavailable. Inspect the sibling response in QC.", file=sys.stderr)
        else:
            print(f"{primary} liability h2={value:.6g} (SE {result[primary]['liability_se']:.6g}), "
                  f"prevalence {detail['population_prevalence']:.5g} ({detail['prevalence_source']}). "
                  "Assumes " + detail["assumption"] + ".")

if __name__=='__main__': main()
