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
from .bank import BASIC, bank, embedded_kernel, gls_mean_kernel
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
             duo_trio_denominator="qr"):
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
    if not available: raise ValueError("No informative sibling, complete-trio or cross-family scores")
    labels=[NAMES[i] for i in available]; scored=[kernels[i] for i in available]
    g=gram_terms(scored,np.unique(families,return_inverse=True)[1],None if x.shape[1]==1 else x)
    values=np.array([k.values(e) for k in scored])/vp
    rho=float(np.clip((e[si]@e[sj]/len(si))/vp,0,.95)) if len(si) else 0.
    h0=float(np.clip(values[labels.index('within')] if 'within' in labels else np.median(values),0,1))
    group={m:[k for k,s in enumerate(labels) if s in eligible] for m,eligible in
           [('joint',NAMES),('existing',EXISTING),('sibling',('within','within_sum','sibship_fisher')),
            ('rdr',('trio_rdr','rdr_fisher'))]}
    joint12 = joint12 or grm is not None
    singleton = joint12 and edges.get("singleton_parent_design", False)
    if joint12 and grm is None and not singleton:
        raise ValueError("joint12 needs the observed --grm on designs with typed sibships")
    if joint12:
        group["joint12"] = list(range(len(labels)))
    if grm is not None and not singleton:
        from .contrast import extend_gram, fit_contrast
        kin, lookup = grm
        missing = [str(i) for i in ids if i not in lookup]
        if missing:
            raise ValueError(f"Observed GRM lacks {len(missing)} eligible offspring, including {missing[0]}")
        index = np.array([lookup[i] for i in ids])
        subkin = kin[index][:, index]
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
        contrast = fit_contrast(subkin, families, e, x, scored)
        if contrast is None:
            notes["contrast_reml"] = "Insufficient variable IBD after sibling and covariate projection"
        else:
            g = extend_gram(g, contrast)
            group["joint12"].append(len(labels))
            values = np.r_[values, contrast["a"] / vp]
            labels.append("contrast_reml")
            notes["contrast_reml"] = {k: v for k, v in contrast.items() if k not in ("traces", "trace_self")}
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
        if not group["joint12"]:
            raise ValueError("No informative duo contrast or adjusted complete-trio component")
        group["joint12_four"] = [j for j,name in enumerate(labels)
                                 if name in chosen | {"trio_rdr", "rdr_fisher"}]
        reduced_groups = {"joint12", "joint12_four"}
        strategy = "singleton_duos_and_adjusted_trios"
    elif joint12 and "trio_trio" in labels and len(group["joint12"]) > 1:
        group["joint12_no_raw_tt"] = [j for j in group["joint12"] if labels[j] != "trio_trio"]
    estimates={}
    pilots={}
    totals=(1-rho)**2*g[0]+2*rho*(1-rho)*g[1]+rho**2*g[2]
    for name,ix in group.items():
        if not ix:continue
        pilot = float(np.clip(np.median(values[ix]), 0, 1)) if name in reduced_groups else h0
        pilots[name] = pilot
        try:
            w=weighting(g,rho,pilot,ix)
            if not np.isfinite(w).all():
                raise ValueError("Nonfinite working weights")
        except (ValueError, LinAlgError) as err:
            if singleton and name != "joint12":
                notes[name]=str(err)
                continue
            raise
        h=float(w@values[ix])
        extended=np.zeros(len(labels)+1); extended[ix]=w;extended[-1]=-h
        work_se=float(np.sqrt(max(0,2*extended@totals@extended)))
        estimates[name]=dict(h2=h,additive_variance=h*vp,working_se=work_se,weights=dict(zip([labels[k] for k in ix],w.tolist())))
    return estimates,dict(people=n,sibling_pairs=len(si),reference_variance=vp,rho=rho,h_pilot=h0,
                          components=dict(zip(labels,values.tolist())),derivatives=dict(zip(BASIC,den.tolist())),
                          duo_trio_first_stage=duo_trio_stage,
                          pair_counts=dict(zip(BASIC,counts.tolist())),unavailable=[nm for nm in (NAMES + (['contrast_reml'] if joint12 else [])) if nm not in labels],
                          working_component_diagnostics=notes,working_pilots=pilots,
                          joint12_strategy=strategy if joint12 else None)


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
    ids=np.asarray(des.ids)[valid]; fam=fam[valid]; y=yy[valid]; x=xx[valid]
    def run(mask):
        return estimate(args.design,data,fam[mask],trio,ids[mask],y[mask],x[mask],args.sib_working,args.rdr_working,
                        grm,joint12=joint12,duo_trio_denominator=getattr(args, "duo_trio_denominator", "qr"))
    result,qc=run(np.ones(len(y),bool))
    qc['working_sib']=args.sib_working;qc['working_rdr']=args.rdr_working
    qc['duo_trio_first_stage']['families_using_partial_origin_in_design'] = des.metadata.get('families_using_partial_origin')
    jk=jackknife_groups(np.asarray(des.blocks)[valid],args.jackknife_groups)
    if jk is not None:
        groups=np.unique(jk);loo={k:[] for k in result}; gaps=[]
        for group in groups:
            try:
                reduced,_=run(jk!=group)
            except (ValueError,LinAlgError) as err:
                gaps.append(dict(group=int(group),reason=str(err)));continue
            for k in loo:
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
            if len(loo['joint12']) != len(groups):
                raise ValueError(f"One or more joint12 delete-group refits failed: {gaps}")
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
        out=csv.DictWriter(f,cols,delimiter='\t',lineterminator='\n');out.writeheader()
        for name,row in result.items():out.writerow(dict(method=name,**{k:row.get(k,'') for k in cols[1:]}))
    qc['weights']={k:v['weights'] for k,v in result.items()}
    Path(str(args.out)+'.qc.json').write_text(json.dumps(qc,indent=2,allow_nan=False)+'\n')
    primary = 'joint12' if joint12 else 'joint'
    print(f"{primary} h2={result[primary]['h2']:.6g}, {len(y)} offspring, {qc['sibling_pairs']} measured sibling pairs")

if __name__=='__main__': main()
