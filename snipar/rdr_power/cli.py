"""Fit the joint quadratic estimator and its matched existing-method comparators."""
import argparse
import csv
import json
import sqlite3
from pathlib import Path

import numpy as np
from scipy.linalg import LinAlgError
from scipy.stats import t as tdist

from snipar.rdr import load_design, phenotypes
from .bank import BASIC, bank, embedded_kernel, gls_mean_kernel, origin_bank, pooled_origin_combinations
from .quadratic import gram_terms, weighting
from .sibship import SibshipDesign
from .trio import quadratic_system

NAMES = [*BASIC, "sibship_fisher", "rdr_fisher"]
EXISTING = ("within", "within_sum", "trio_rdr", "sibship_fisher", "rdr_fisher")


def read_edges(path, design):
    with sqlite3.connect(path) as db:
        size = db.execute("SELECT COUNT(*) FROM cross_pairs").fetchone()[0]
        arrays = [np.empty(size, dtype=k) for k in (np.int32, np.int32, np.int8, float, float)]
        cur = db.execute("SELECT i,j,channel,q,r FROM cross_pairs")
        k=0
        while chunks := cur.fetchmany(65536):
            stop=k+len(chunks)
            for a, col in zip(arrays,np.asarray(chunks).T):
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
        singleton=(len(fam)==len(set(fam)) and modes <= {"duo","trio"} and "trio" in modes)
    return dict(zip(("i","j","chan","q","r"),arrays),ids=design.ids,sib=sib,singleton_parent_design=singleton),np.asarray(fam)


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
    return dict(ids=np.asarray(design.ids)[g.people],R=g.r.toarray(),B=g.b.toarray(),C=g.c.toarray(),
                excluded=np.asarray(pairs,dtype=int).reshape(-1,2))


def estimate(database, edges, families, trios, ids, y, x, sib_params, trio_params, grm=None, joint12=False,
             duo_trio_denominator="qr", origin_resolved=False, ibd_working_se=False, ibd_se_probes=128, ibd_se_seed=87131,
             converged_components=False, ibd_working_weights=False, return_fixed_anchor=False):
    if ibd_working_weights and grm is None:
        raise ValueError("Fitted IBD weights require the observed --grm")
    converged_components = converged_components or ibd_working_weights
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
            sk=[trios[s][np.ix_(select,select)].astype(float) for s in ("R","B","C")]
            try:
                a,_,_=quadratic_system([*sk,np.eye(len(select))],trio_params,direct_kernel=True)
                rdr=embedded_kernel(trios['ids'][select],ids,a)
            except (LinAlgError,ValueError) as err:
                notes['rdr_fisher']=str(err)
    kernels.append(rdr)
    available=[i for i,z in enumerate(kernels) if z is not None]
    labels=[NAMES[i] for i in available]; scored=[kernels[i] for i in available]
    baseline_count = len(scored)
    response = np.ones(baseline_count)
    origin_stages = {}
    if origin_resolved:
        resolved = edges.get("origin_edges", edges)
        if "q_origin" not in resolved:
            raise ValueError("Expected origin-specific IBD columns from design --origin-resolved")
        new_labels, new_scores, derivatives, origin_stages = origin_bank(
            resolved, ids, duo_trio_denominator=duo_trio_denominator)
        labels.extend(new_labels)
        scored.extend(new_scores)
        response = np.r_[response, derivatives]
    if not scored:
        raise ValueError("No informative sibling, complete-trio or cross-family scores")
    values=np.array([k.values(e) for k in scored])/vp
    pilot_values = values.copy()
    component_fits = {}
    if converged_components:
        from .converged import BlockREML, fit_trios
        kernel_options = {"return_kernel": True} if ibd_working_weights else {}
        if sib is not None:
            component_fits["sibship_fisher"] = BlockREML(design.groups, x, y).fit(
                sib_params, ("a", "h", "e"), **kernel_options)
        if rdr is not None:
            component_fits["rdr_fisher"] = fit_trios(
                ids, trios["ids"][select], sk, x, y, trio_params, **kernel_options)
        if not component_fits and not ibd_working_weights:
            raise ValueError("No identifiable whole-sibship or complete-trio covariance component")
        for label, details in component_fits.items():
            j = labels.index(label)
            if ibd_working_weights:
                scored[j] = details.pop("kernel")
            details["one_step_h2"] = float(values[j])
            values[j] = details["coefficients"]["a"] / vp
            details["converged_h2"] = float(values[j])
        notes["converged_components"] = dict(
            fits=component_fits, working_influences="pilot Fisher kernels",
            working_weights="same pilot inputs and covariance as the one-step bank")
        if ibd_working_weights:
            notes["converged_components"].update(working_influences="expected Fisher at converged REML fits",
                working_weights="fitted genome-wide IBD + sibship + residual")
    g=gram_terms(scored,np.unique(families,return_inverse=True)[1],None if x.shape[1]==1 else x)
    rho=float(np.clip((e[si]@e[sj]/len(si))/vp,0,.95)) if len(si) else 0.
    pilot_value = values[labels.index('within')] if 'within' in labels else (np.median(pilot_values[:baseline_count]) if baseline_count else 0.)
    h0=float(np.clip(pilot_value,0,1))
    group={m:[k for k,s in enumerate(labels) if s in eligible] for m,eligible in
           [('joint',NAMES),('existing',EXISTING),('sibling',('within','within_sum','sibship_fisher')),
            ('rdr',('trio_rdr','rdr_fisher'))]}
    joint12 = joint12 or grm is not None
    singleton = joint12 and edges.get("singleton_parent_design", False)
    if joint12 and grm is None and not singleton:
        raise ValueError("joint12 needs the observed --grm on designs with typed sibships")
    if joint12:
        group["joint12"] = list(range(baseline_count))
    contrast = None
    fixed_gram = g if return_fixed_anchor else None
    fixed_contrast = None
    dense_fixed_contrast = None
    if ibd_working_se and grm is None:
        raise ValueError("IBD working SEs require the observed --grm")
    if grm is not None and (not singleton or ibd_working_se or ibd_working_weights):
        kin, lookup = grm
        missing = [str(i) for i in ids if i not in lookup]
        if missing:
            raise ValueError(f"Observed GRM lacks {len(missing)} eligible offspring, including {missing[0]}")
        index = np.array([lookup[i] for i in ids])
        subkin = kin[index][:, index]
    if grm is not None and not singleton:
        from .contrast import extend_gram, fit_contrast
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
        contrast = fit_contrast(subkin, families, e, x, scored, combinations, accelerated=origin_resolved or ibd_working_weights,
                                retain_influence=ibd_working_se or ibd_working_weights,
                                fixed_pilot=(.4, .6) if return_fixed_anchor else None)
        if contrast is None:
            notes["contrast_reml"] = "Insufficient variable IBD after sibling and covariate projection"
        else:
            if return_fixed_anchor:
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
        trio_score = "rdr_fisher" if "rdr_fisher" in labels else "trio_rdr"
        chosen = {"duo_duo", "duo_trio", trio_score}
        group["joint12"] = [j for j,name in enumerate(labels) if name in chosen]
        if not group["joint12"] and not origin_resolved:
            raise ValueError("No informative duo contrast or adjusted complete-trio component")
        group["joint12_four"] = [j for j,name in enumerate(labels)
                                 if name in chosen | {"trio_rdr", "rdr_fisher"}]
        reduced_groups = {"joint12", "joint12_four"}
        strategy = "singleton_duos_and_adjusted_trios"
    elif joint12 and "trio_trio" in labels and len(group["joint12"]) > 1:
        group["joint12_no_raw_tt"] = [j for j in group["joint12"] if labels[j] != "trio_trio"]
    if origin_resolved:
        if not joint12:
            raise ValueError("Origin-resolved weighting is available in joint12")
        primary = group["joint12"]
        # The singleton design retains the adjusted trio moment and the two
        # duo channels. It excludes the raw trio–trio moment in both fits.
        split_channels = {"duo_duo", "duo_trio"} if singleton else set(BASIC[1:7])
        origin_subset = [j for j, label in enumerate(labels) if ":" in label and label.split(":")[0] in split_channels]
        keep_primary = [j for j in primary if labels[j] not in BASIC[1:7]]
        group["joint12_origin"] = keep_primary + origin_subset
        if not group["joint12_origin"] or not np.any(response[group["joint12_origin"]]):
            raise ValueError("No informative response in the origin-resolved joint estimator")
    if converged_components:
        sibling_he = {"within", "within_sum"}
        for base in ("existing", "joint12", "joint12_origin"):
            if base not in group:
                continue
            for suffix, remove in (("_no_sibling_he", sibling_he),
                                   ("_no_simple_he", sibling_he | {"trio_rdr"})):
                if any(labels[j] in remove for j in group[base]):
                    group[base + suffix] = [j for j in group[base] if labels[j] not in remove]
    estimates={}
    pilots={}
    origin_weight_diagnostics = {}
    totals=(1-rho)**2*g[0]+2*rho*(1-rho)*g[1]+rho**2*g[2]
    if ibd_working_weights:
        from .working_ibd import IBDCovariance
        from .ibd_weights import bank_traces, fit_weights
        covariance_model = IBDCovariance(subkin, families, x)
        theta = covariance_model.fit(y)
        covariance_model.ensure_psd(theta)
        all_scores = scored if contrast is None else [*scored, contrast["influence"]]
        traces, samples, method = bank_traces(covariance_model, theta, all_scores, g, ibd_se_probes, ibd_se_seed)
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
        if name.endswith(("_no_simple_he", "_no_sibling_he")):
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
    if origin_resolved:
        notes["origin_resolved"] = dict(
            response=dict(zip(labels, response.tolist())), stages=origin_stages,
            normalization="raw origin score q_o / sqrt(sum(q_o**2)); legacy scores have unit response",
            working_covariance=origin_weight_diagnostics,
            weights_times_response=estimates["joint12_origin"]["response_weights"])
    if converged_components:
        notes["converged_components"]["one_step_h2_at_same_weights"] = {
            name: v["one_step_h2_at_same_weights"] for name, v in estimates.items()}
    if ibd_working_se and not ibd_working_weights:
        from .working_ibd import IBDCovariance, RatioInfluence, model_se
        covariance_model = IBDCovariance(subkin,families,x)
        theta = covariance_model.fit(y)
        covariance_model.ensure_psd(theta)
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
    if return_fixed_anchor:
        from snipar.rdr_snp_ibd import fixed_operator
        indices = group["joint12"]
        weights = weighting(fixed_gram, .2, .4, indices)
        coefficients = dict(zip((labels[i] for i in indices), weights))
        diagnostics["fixed_anchor"] = fixed_operator(x, labels, scored, coefficients, fixed_contrast,
                                                    dense_operator=dense_fixed_contrast)
        diagnostics["fixed_weights"] = coefficients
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
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('design','phenotypes','out'):p.add_argument('--'+key,required=True,type=Path)
    if joint12:
        p.add_argument('--grm', type=Path, help='Observed IBD from reml-grm; optional on all-singleton duo/trio designs')
        p.add_argument('--grm-ids', type=Path, help='Aligned ID .npy for an external SciPy sparse NPZ')
        p.add_argument('--converged-components', action='store_true',
                       help='Fit whole-sibship and complete-trio components by separate iterated REML. '
                            'Working weights and working SEs still use their pilot Fisher kernels.')
        p.add_argument('--ibd-working-weights', action='store_true',
                       help='Fit IBD + sibship + residual covariance and use it to weight all available scores '
                            'and their common phenotype denominator. Evaluates REML score kernels at convergence. '
                            'Requires --grm. Refits weights for every delete group.')
        p.add_argument('--ibd-working-se', action='store_true',
                       help='Also report model-based SEs from fitted genome-wide diploid IBD, shared sibship and residual covariance.')
        p.add_argument('--ibd-se-probes', type=int, default=128,
                       help='Rademacher probes for the IBD SE trace (at least 16); zero gives an exact trace. Samples up to 384 use exact traces.')
        p.add_argument('--ibd-se-seed', type=int, default=87131, help='Seed for IBD working-SE trace probes.')
        p.add_argument('--origin-resolved', action='store_true',
                       help='Jointly weight the PP, PM, MP, MM and unresolved cross-family transmission scores. Requires a design built with --origin-resolved.')
        p.add_argument('--duo-trio-denominator', choices=('qr', 'q2'), default='qr',
                       help='Duo–trio score only: sum Q*R (qr, default) or sum Q squared (q2). '
                            'For q2, check transmission IBD scale and parent-of-origin calibration.')
    p.add_argument('--trait',default='y');p.add_argument('--covariates',nargs='*',default=[])
    p.add_argument('--sib-working',nargs=3,type=float,default=[.4,.1,.5],metavar=('A','HOME','E'))
    p.add_argument('--rdr-working',nargs=4,type=float,default=[.4,0,0,.6],metavar=('R','B','C','I'))
    p.add_argument('--trio-grms',type=Path,help='Observed complete-trio kernels for a previous design cache')
    p.add_argument('--jackknife-groups',type=int,default=12,help='Number of balanced groups of dependence blocks; 0 for point estimate and working-model SE only')
    args=p.parse_args(argv)
    if args.jackknife_groups in (1,2) or args.jackknife_groups<0:p.error("--jackknife-groups must be zero or at least 3")
    if getattr(args,"ibd_working_se",False) or getattr(args,"ibd_working_weights",False):
        if args.grm is None:
            p.error("IBD working weights and SEs require the observed --grm")
        if args.ibd_se_probes < 0 or 0 < args.ibd_se_probes < 16:
            p.error("--ibd-se-probes must be zero or at least 16")
        if args.ibd_se_seed < 0:
            p.error("--ibd-se-seed must be nonnegative")
    des=load_design(args.design,memory=False)
    grm = None
    if joint12 and args.grm is not None:
        from snipar.rdr_reml_grm import load, validate_sibling_source
        validate_sibling_source(args.grm, args.grm_ids, des.metadata)
        kin, kin_ids = load(args.grm, args.grm_ids)
        grm = (kin, {key: i for i, key in enumerate(kin_ids)})
    yy,xx=phenotypes(des,args.phenotypes,args.trait,args.covariates)
    valid=np.isfinite(yy)&np.isfinite(xx).all(axis=1)
    data,fam=read_edges(args.design,des);trio=read_trios(args.trio_grms,des)
    if getattr(args, "origin_resolved", False):
        data["origin_edges"] = read_origin_edges(args.design, des)
    ids=np.asarray(des.ids)[valid]; fam=fam[valid]; y=yy[valid]; x=xx[valid]
    def run(mask, full=False):
        return estimate(args.design,data,fam[mask],trio,ids[mask],y[mask],x[mask],args.sib_working,args.rdr_working,
                        grm,joint12=joint12,duo_trio_denominator=getattr(args, "duo_trio_denominator", "qr"),
                        origin_resolved=getattr(args,"origin_resolved",False),
                        converged_components=getattr(args,"converged_components",False),
                        ibd_working_weights=getattr(args,"ibd_working_weights",False),
                        ibd_working_se=full and getattr(args,"ibd_working_se",False),
                        ibd_se_probes=getattr(args,"ibd_se_probes",128),ibd_se_seed=getattr(args,"ibd_se_seed",87131))
    result,qc=run(np.ones(len(y),bool),full=True)
    qc['working_sib']=args.sib_working;qc['working_rdr']=args.rdr_working
    qc['duo_trio_first_stage']['families_using_partial_origin_in_design'] = des.metadata.get('families_using_partial_origin')
    jk=jackknife_groups(np.asarray(des.blocks)[valid],args.jackknife_groups)
    if jk is not None:
        groups=np.unique(jk);loo={k:[] for k in result}; gaps=[]
        full_components = qc["working_component_diagnostics"].get("converged_components", {}).get("fits", {})
        for group in groups:
            try:
                reduced,reduced_qc=run(jk!=group)
                if full_components:
                    retained = reduced_qc["working_component_diagnostics"]["converged_components"]["fits"]
                    if retained.keys() != full_components.keys():
                        raise ValueError("Deleting the group removed a full-sample converged REML component")
            except (ValueError,LinAlgError) as err:
                gaps.append(dict(group=int(group),reason=str(err)));continue
            for k in loo:
                if (getattr(args, "ibd_working_weights", False) and k in ("joint12", "joint12_origin")
                        and k in reduced and reduced[k]["weights"].keys() != result[k]["weights"].keys()):
                    gaps.append(dict(group=int(group), reason=f"Deleting the group changed the {k} score bank"))
                    continue
                if k in reduced:
                    loo[k].append(reduced[k]['h2'])
                elif k == "joint12_no_raw_tt" and "joint12" in reduced and "trio_trio" not in reduced["joint12"]["weights"]:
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
            if len(v)==len(groups):
                se=float(np.std(v)*np.sqrt(len(groups)-1))
                radius=float(tdist.ppf(.975,len(groups)-1))*se
                result[name].update(jackknife_se=se,lower_95=result[name]['h2']-radius,upper_95=result[name]['h2']+radius)
    else:
        qc['jackknife_groups']=0
        if joint12 and args.jackknife_groups:
            raise ValueError("At least three independent dependency blocks are required for grouped inference")
    args.out.parent.mkdir(exist_ok=True,parents=True)
    with Path(str(args.out)+'.estimates.tsv').open('w',newline='') as f:
        cols=['method','h2','additive_variance','working_se','jackknife_se','lower_95','upper_95']
        if getattr(args,"ibd_working_se",False) or getattr(args,"ibd_working_weights",False):
            cols.extend(["ibd_working_se","ibd_working_se_mcse"])
        out=csv.DictWriter(f,cols,delimiter='\t',lineterminator='\n');out.writeheader()
        for name,row in result.items():out.writerow(dict(method=name,**{k:row.get(k,'') for k in cols[1:]}))
    qc['weights']={k:v['weights'] for k,v in result.items()}
    Path(str(args.out)+'.qc.json').write_text(json.dumps(qc,indent=2,allow_nan=False)+'\n')
    primary = 'joint12_origin' if getattr(args,'origin_resolved',False) else ('joint12' if joint12 else 'joint')
    print(f"{primary} h2={result[primary]['h2']:.6g}, {len(y)} offspring, {qc['sibling_pairs']} measured sibling pairs")

if __name__=='__main__': main()
