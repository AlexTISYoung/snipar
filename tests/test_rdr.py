"""Exercise the full sparse TSV CLI against direct, dense founder-label moments."""
import csv
import itertools
import tempfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np

from snipar import rdr
from snipar import rdr_ibd as ibd


def tsv(p,header,rows):
    with p.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(header.split()); w.writerows(rows)


def check(fixture, nclans=18, *, complete_pairs=False):
    rng=np.random.default_rng(4083)
    ped,geno,origin,phen,seg=[],[],[],[],[]
    blocks=6
    all_clans=[]
    true_mids=[]; all_geno=[]; all_origin=[]
    # Sibling-only, duo, trio, and sibling-plus-duo families per pedigree.
    for clan in range(nclans):
        fam_data=[]
        genos={}
        mids=[]
        for f,(n,pg) in enumerate(((2,0),(1,1),(1,2),(2,1),(1+int(complete_pairs),2),(2,0))):
            name=f"c{clan}f{f}"; parents=[name+'m',name+'p']
            ids=[name+str(i) for i in range(n)]
            first=np.stack([rng.integers(2,size=blocks),rng.integers(2,size=blocks)+2])
            second=np.stack([np.repeat(4+2*f,blocks),np.repeat(5+2*f,blocks)])
            adults=[first,second]
            # Alternate known parent across families/clans. Adult copy index
            # within the observed parent is deliberately unrelated to child phase.
            known=[] if not pg else ([clan%2] if pg==1 else [0,1])
            geno.extend(parents[k] for k in known)
            for k in (0,1):
                genos[parents[k]]=adults[k]
            mids.append(np.eye(16)[np.array(adults)].sum(axis=(0,1))/2)
            transmissions=[]
            x=rng.normal(size=n); y=.2*x+rng.normal(size=n)
            for j,kid in enumerate(ids):
                geno.append(kid)
                ped.append([name,kid,*parents,f'c{clan}'])
                phen.append([kid,y[j],x[j]])
                t=np.stack([a[rng.integers(2,size=blocks),np.arange(blocks)] for a in adults])
                transmissions.append(t)
                switch=rng.integers(2,size=blocks)
                genos[kid]=np.take_along_axis(t,np.stack([switch,1-switch]),axis=0)
                for b in range(blocks):
                    for k in (0,1):
                        all_origin.append([kid,parents[k],1,b,b+1,int(switch[b]!=k)])
                if pg==1:
                    for b in range(blocks):
                        origin.append([kid,parents[known[0]],1,b,b+1,int(switch[b]!=known[0])])
            z=np.zeros((n,blocks,16))
            for side in range(2):
                t=np.eye(16)[np.array(transmissions)[:,side]]
                center=(np.eye(16)[adults[side]].mean(0) if side in known else t.mean(0))
                z+=t-center
            g=np.eye(16)[np.array(transmissions)].sum(axis=1)
            fam_data.append((ids,z,g,pg))
        for (i,u),(j,v) in itertools.combinations(genos.items(),2):
            for a,b in itertools.product(range(2),repeat=2):
                for k in np.flatnonzero(u[a]==v[b]):
                    seg.append([i,a,j,b,1,k,k+1])
        all_geno.extend(genos)
        all_clans.append(fam_data); true_mids.append(mids)
    # Reversed, partly duplicate records check coalescing; unordered on disk.
    base=seg[:15]
    seg += [[j,k,i,h,c,a,(a+b)/2] for i,h,j,k,c,a,b in base]
    rng.shuffle(seg); rng.shuffle(phen)
    tsv(fixture/'seg','id1 hap1 id2 hap2 chrom start_cm end_cm',seg)
    tsv(fixture/'orig','child_id parent_id chrom start_cm end_cm hap',origin)
    tsv(fixture/'ph','id y age',phen)
    tsv(fixture/'ped','family_id child_id mother_id father_id block_id',ped)
    tsv(fixture/'gen','id',((v,) for v in geno))
    tsv(fixture/'mask','chrom start_cm end_cm',[[1,0,blocks]])
    args=SimpleNamespace(pedigree=fixture/'ped',phenotypes=fixture/'ph',segments=fixture/'seg',
                         origins=fixture/'orig',mask=fixture/'mask',genotyped=fixture/'gen',
                         trait='y',covariates=['age'],out=fixture/'out',tmpdir=fixture,ibd2=False,origin_policy='fallback',denominator='qr')
    rdr.build_design(args)
    design=rdr.load_design(args.out,memory=True)
    y,x=rdr.phenotypes(design,args.phenotypes,"y",["age"])
    estimates,components,qc=rdr.fit_arrays(design,y,x,include_within=True,min_first_stage_f=0.)
    xx=np.column_stack((np.ones(len(x)),x))
    e=y-xx@np.linalg.lstsq(xx,y,rcond=None)[0]
    position={k:i for i,k in enumerate(design.ids)}
    num=np.zeros(7); qr=np.zeros(7); q2=np.zeros(7)
    wibd=[]; wu=[]
    for clan in all_clans:
        for home,z,g,_ in clan:
            if len(home)==2:
                wibd.append((g[0]*g[1]).sum()/(2*blocks))
                wu.append(-.5*(e[position[home[0]]]-e[position[home[1]]])**2)
        for (a,az,ag,pa),(b,bz,bg,pb) in itertools.combinations(clan,2):
            c=ibd.COMPONENT[tuple(sorted((ibd.CLASSES[pa],ibd.CLASSES[pb])))]
            q=np.einsum("ilk,jlk->ij",az,bz)/(2*blocks)
            r=np.einsum("ilk,jlk->ij",ag,bg)/(2*blocks)
            prod=np.outer([e[position[k]] for k in a],[e[position[k]] for k in b])
            num[c]+=(q*prod).sum(); qr[c]+=(q*r).sum(); q2[c]+=(q*q).sum()
    ss=np.array(wibd)-np.mean(wibd)
    num[0]=ss@wu; qr[0]=q2[0]=ss@ss
    vp=(e@e)/len(e)
    np.testing.assert_allclose([r["sum_q2"] for r in components[:7]],q2,atol=1e-12)
    np.testing.assert_allclose([r["sum_q_r"] for r in components[:7]],qr,atol=1e-12)
    np.testing.assert_allclose([r["h2"] for r in components[:7]],num/(qr*vp),atol=1e-11)
    # Build the second HE and original RDR partial slope directly from
    # founder-copy vectors. Include all zero-sharing between-clan pairs.
    sib_sum=[]; trio_rows=[]
    for clan,(fam,mids) in enumerate(zip(all_clans,true_mids)):
        for f,((kids,_,g,nparents),mid) in enumerate(zip(fam,mids)):
            if len(kids)==2:
                sib_sum.append(.5*(e[position[kids[0]]]+e[position[kids[1]]])**2)
            if nparents==2:
                trio_rows.extend((clan,position[k],g[a],mid) for a,k in enumerate(kids))
    np.testing.assert_allclose(components[7]["h2"],ss@np.array(sib_sum)/(ss@ss)/vp)
    tt=[]
    for (ca,i,g,m),(cb,j,g2,m2) in itertools.combinations(trio_rows,2):
        if ca==cb:
            r=(g*g2).sum()/(2*blocks)
            b=(m*m2).sum()/(2*blocks)
            c=(g*m2+m*g2).sum()/(2*blocks)
        else:
            r=b=c=0.
        tt.append((r,b,c,e[i]*e[j]))
    rr,bb,cc,yy=np.array(tt).T
    z=np.column_stack((np.ones_like(bb),bb,cc))
    qrdr=rr-z@np.linalg.lstsq(z,rr,rcond=None)[0]
    np.testing.assert_allclose(components[8]["sum_q2"],qrdr@qrdr,atol=1e-11)
    np.testing.assert_allclose(components[8]["h2"],qrdr@yy/(qrdr@qrdr)/vp,atol=1e-10)
    assert components[8]["informative_pairs"]==len(tt)
    # Joint dyadic sandwich includes shared cross-/RDR endpoints and removes
    # all duplicated edge blocks, including pairs with zero child IBD.
    sub=np.flatnonzero(np.isfinite(y))
    col=rdr._collect(design,np.isfinite(y),xx,e,vp,False,"qr",joint=True)
    ni=9; nb=len(design.block_names)
    for h in (.2,-.8):
        edge={}; gradient=np.zeros((ni,len(x.T)+1)); all_d=np.zeros(ni)
        def add(a,b,c,score,deriv):
            bb1,bb2=sorted((design.blocks[a],design.blocks[b]))
            edge.setdefault((bb1,bb2),np.zeros(ni))[c]+=score-h*vp*deriv
            all_d[c]+=deriv
        for a,b,c,qq,r,_ in zip(*design.cross):
            add(a,b,c,qq*e[a]*e[b],qq*r)
            gradient[c]-=qq*(xx[a]*e[b]+xx[b]*e[a])
        for chan,sign in ((0,-1),(7,1)):
            ii,jj,rv,_=design.sib
            u=.5*sign*(e[ii]+sign*e[jj])**2
            rp=rv-rv.mean()
            for a,b,ul,rl in zip(ii,jj,u-u.mean(),rp):
                add(a,b,chan,rl*ul,rl**2)
                gradient[chan]-=sign*rl*(e[a]+sign*e[b])*(xx[a]+sign*xx[b])
        yr=yy-z@np.linalg.lstsq(z,yy,rcond=None)[0]
        for ((_,a,_,_),(_,b,_,_)),qq,u in zip(itertools.combinations(trio_rows,2),qrdr,yr):
            add(a,b,8,qq*u,qq**2)
            gradient[8]-=qq*(xx[a]*e[b]+xx[b]*e[a])
        nodes=np.zeros((nb,ni)); dup=np.zeros((ni,ni))
        for (a,b),zz in edge.items():
            nodes[a]+=zz
            if a!=b:
                nodes[b]+=zz; dup+=np.outer(zz,zz)
        for b in range(nb):
            choose=design.blocks==b
            nodes[b]+=gradient@np.linalg.solve(xx.T@xx,xx[choose].T@e[choose])
            nodes[b]-=h*all_d*(e[choose]@e[choose]-vp*choose.sum())/len(e)
        nodes-=nodes.mean(0)
        mat=col[-1][0]
        got=mat[:ni,:ni]-h*(mat[:ni,ni:]+mat[ni:,:ni])+h*h*mat[ni:,ni:]
        np.testing.assert_allclose(got,(nodes.T@nodes-dup)*nb/(nb-1),atol=1e-9)
    val={r["estimator"]:r["h2"] for r in estimates}
    np.testing.assert_allclose(val["cross_pooled"],num[1:].sum()/qr[1:].sum()/vp)
    np.testing.assert_allclose(val["augmented_pooled"],num.sum()/qr.sum()/vp)
    assert "cross_gmm" in val and qc["cross_primary"]=="cross_gmm"

    # Independent block-sandwich and optimal-weight calculations on exactly
    # the six cross moments. Every informative edge in this fixture lies in
    # one block. Adjust for both OLS and estimated phenotype variance.
    i,j,c,q,r,_=design.cross
    nblock=len(design.block_names)
    ss=np.zeros((nblock,6)); dd=np.zeros_like(ss); gg=np.zeros((6,xx.shape[1]))
    for ii,jj,cc,qq,rr in zip(i,j,c,q,r):
        bb=design.blocks[ii]; cc-=1
        assert bb==design.blocks[jj]
        ss[bb,cc]+=qq*e[ii]*e[jj]; dd[bb,cc]+=qq*rr
        gg[cc]-=qq*(xx[ii]*e[jj]+xx[jj]*e[ii])
    beta_if=np.array([xx[design.blocks==b].T@e[design.blocks==b] for b in range(nblock)])
    ss+=beta_if@np.linalg.inv(xx.T@xx)@gg.T
    vi=np.bincount(design.blocks,weights=e*e-vp)/len(e)
    dd=vp*dd+vi[:,None]*qr[None,1:]
    def omega(h):
        z=ss-h*dd
        z-=z.mean(axis=0)
        return z.T@z*nblock/(nblock-1)
    alpha=np.linalg.solve(omega(val["cross_pooled"]),qr[1:])
    truth=alpha@num[1:]/(alpha@qr[1:])/vp
    np.testing.assert_allclose(val["cross_gmm"],truth,atol=1e-10)
    chosen=next(a for a in estimates if a["estimator"]=="cross_gmm")
    np.testing.assert_allclose(chosen["se"],np.sqrt(alpha@omega(truth)@alpha)/abs(vp*(alpha@qr[1:])),atol=1e-10)
    # An incomplete phenotype changes only the outcome layer; disk and RAM
    # code paths agree, including block dyads that straddle batch boundaries.
    y=y.copy();y[::9]=np.nan
    original=rdr.BATCH
    rdr.BATCH=3
    try:
        disk=rdr.fit_arrays(rdr.load_design(args.out),y,x,include_within=True,ibd2=True)[0]
        mem=rdr.fit_arrays(design,y,x,include_within=True,ibd2=True)[0]
    finally:
        rdr.BATCH=original
    for a,b in zip(disk,mem):
        np.testing.assert_allclose([a["h2"],a["se"]],[b["h2"],b["se"]],rtol=1e-10)
    assert all(not x["estimator"].startswith("joint") for x in rdr.fit_arrays(design,y,x,include_within=False)[0])
    assert any(x["estimator"]=="joint_pooled" for x in rdr.fit_arrays(design,y,x)[0])
    se=rdr.fit_arrays(design,y,x,weights={"within":2.})[0]
    np.testing.assert_allclose([r["h2"] for r in se if r["estimator"]=="within_only"],
                               [r["h2"] for r in se if r["estimator"]=="joint_fixed"])



def test_dyadic_covariance_and_weak_first_stage():
    # Six score components use overlapping dyads; multiple observations on
    # one unordered pair of blocks must enter the subtraction as one vector.
    rng=np.random.default_rng(32)
    nb=34
    n=nb*2
    block=np.repeat(np.arange(nb),2)
    ii,jj=np.triu_indices(n,1)
    c=rng.integers(1,7,len(ii))
    q=rng.normal(0,.03,len(ii))
    r=1.5*q+rng.normal(0,.015,len(ii))
    ed=block[ii]*nb+block[jj]
    order=np.argsort(ed,kind="stable")
    cross=tuple(a[order] for a in (ii,jj,c,q,r,ed))
    d=rdr.Design(Path("memory"),np.arange(n),block,tuple(range(nb)),
                 (np.array([],int),np.array([],int),np.array([]),np.array([])),{},cross)
    x=np.column_stack((np.ones(n),rng.normal(size=n)))
    y=rng.normal(size=n)
    e=y-x@np.linalg.lstsq(x,y,rcond=None)[0]
    vp=np.mean(e**2)
    totals,count,qs,qr,support,vd,poly=rdr._collect(d,np.ones(n,bool),x,e,vp,False,"qr")
    for h in (.1,-1.,.6):
        edge={}
        grad=np.zeros((6,2))
        for i,j,chan,qq,rr in zip(ii,jj,c,q,r):
            a,b=block[i],block[j]
            v=edge.setdefault((a,b),np.zeros(6))
            v[chan-1]+=qq*(e[i]*e[j]-h*vp*rr)
            grad[chan-1]-=qq*(x[i]*e[j]+x[j]*e[i])
        endpoint=np.zeros((nb,6));duplicate=np.zeros((6,6))
        for (a,b),z in edge.items():
            endpoint[a]+=z
            if a!=b:
                endpoint[b]+=z
                duplicate+=np.outer(z,z)
        for b in range(nb):
            sel=block==b
            endpoint[b]+=grad@np.linalg.solve(x.T@x,x[sel].T@e[sel])
            endpoint[b]-=h*qr[1:]*(e[sel]@e[sel]-vp*sel.sum())/n
        endpoint-=endpoint.mean(axis=0)
        m=poly[0]
        cv=m[:7,:7]-h*(m[:7,7:]+m[7:,:7])+h*h*m[7:,7:]
        np.testing.assert_allclose(cv[1:,1:],(endpoint.T@endpoint-duplicate)*nb/(nb-1),atol=1e-10)
    # Invert the fixed pooled statistic directly on a grid, including a weak
    # derivative producing a complemented (two-ray) confidence set.
    mat=np.eye(14)
    for mean,deriv in ((2.,.15),(0.,.2),(1.,4.),(-4.,4.)):
        ci=rdr._score_confidence_set(mean,deriv,mat,np.array([1]))
        for t in np.linspace(-32,32,501):
            included=any((lo is None or lo<=t) and (hi is None or t<=hi) for lo,hi in ci)
            assert included==((mean-deriv*t)**2<=1.95996398454**2*(1+t*t))


def test_observed_hbd():
    from snipar import rdr_hbd
    with tempfile.TemporaryDirectory() as temp:
        d=Path(temp)
        # Three sib pairs: valid self-relatedness on the first half of the
        # chromosome; contradictory one-to-one topology; and valid HBD with
        # zero sharing. The last pair still needs a negative self adjustment.
        tsv(d/"ped","family_id child_id mother_id father_id block_id",[
            [f"f{p}",str(2*p+i+1),f"m{p}",f"p{p}",f"b{p}"] for p in range(3) for i in (0,1)])
        tsv(d/"gen","id",[[i] for i in range(1,7)])
        tsv(d/"mask","chrom start_cm end_cm",[[1,0,2]])
        tsv(d/"seg","id1 hap1 id2 hap2 chrom start_cm end_cm",[
            [1,0,2,0,1,0,1],[2,0,1,1,1,0,1],[1,0,2,1,1,1,2],
            [3,0,4,0,1,0,1],[1,0,2,0,1,.5,1]])
        tsv(d/"hbd","id chrom start_cm end_cm",[[1,1,0,1],[1,1,.5,1],[3,1,0,1],[5,1,0,1]])
        args=SimpleNamespace(pedigree=d/"ped",genotyped=d/"gen",segments=d/"seg",mask=d/"mask",
                             origins=None,tmpdir=d,origin_policy="partial",out=d/"plain")
        plain=rdr.build_design(args)
        assert plain["sib_pairs"]==3
        args.design=d/"plain";args.hbd=d/"hbd";args.out=d/"updated"
        got=rdr_hbd.add_hbd(args)
        assert got["hbd_incompatible_sib_pairs"]==1 and got["sib_pairs"]==3
        args.out=d/"direct"
        again=rdr.build_design(args)
        for a,b in zip(rdr.load_design(d/"updated").sib,rdr.load_design(d/"direct").sib):
            np.testing.assert_allclose(a,b,equal_nan=True)
        i,j,pred,_=rdr.load_design(d/"updated").sib
        assert list(zip(i,j))==[(0,1),(2,3),(4,5)]
        np.testing.assert_allclose(pred,[.5,0.,-.25])
        np.testing.assert_allclose(rdr.load_design(d/"updated").r_plus,[1.,.5,.25])
        np.testing.assert_allclose(rdr.load_design(d/"updated",strict_siblings=True).sib[2],[.5,-.25])
        assert again["hbd_incompatible_sib_pairs"]==1


def test_observed_segregation():
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))


if __name__=="__main__":
    test_observed_segregation()
    test_dyadic_covariance_and_weak_first_stage()
    test_observed_hbd()
    print("Founder-label Q/R, IV slopes, joint score covariance and optimal weights verified.")
