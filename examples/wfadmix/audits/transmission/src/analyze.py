"""Check finite populations and derive demographic predictions from observed entry summaries."""
from pathlib import Path
import argparse,csv,math,statistics
import numpy as np
from run import CELLS,ROOT
OUT=ROOT/'results'

def grid(name):
    if name=='toy':
        return [np.arange(32)/32]*4
    a=np.loadtxt(ROOT/'map'/(name+'.tsv'),skiprows=1)
    return [a[a[:,0]==c,2] for c in range(1,23)]

def kernel(name):
    blocks=grid(name)
    dist=np.concatenate([np.abs(t[:,None]-t).ravel() for t in blocks])
    K=np.exp(-2*dist)
    return sum(map(len,blocks)),dist,K,(1-K)/2

def age_weights(K,r):
    return np.array([K.sum()/2]+[np.dot(K,K*(1-r)**(age-1))/4 for age in range(1,20)])

def read(p):
    with p.open() as f:
        return [{k:float(v) if k!='mode' and k!='architecture' else v for k,v in row.items()} for row in csv.DictReader(f,delimiter='\t')]
def save(name,rows):
    with (OUT/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        for row in rows:w.writerow({k:(f'{v:.11g}' if isinstance(v,float) else v) for k,v in row.items()})
def meanse(v):
    a=[e for e in v if math.isfinite(e)]
    return (statistics.mean(a),statistics.stdev(a)/len(a)**.5) if len(a)>1 else (math.nan,math.nan)
def verify(p,closed,sex,n,weights):
    assert len(p)==21 and p[0]['info']==0 and p[0]['sib_ss']==0
    for t,y in enumerate(p):
        assert y['adult']==t
        y['gapG']=y['A_G']-y['B_G']
        y['gapP']=y['A_P']-y['B_P']
        if t==20:continue
        y['C_error']=p[t+1]['C']-y['C']-y['dC'] if not sex and t<19 else math.nan
        if t:
            assert abs(y['beta']-1-(y['C']-y['T'])/y['D'])<1.e-8
            if t>1 and math.isfinite(y['old_beta']) and math.isfinite(y['new_beta']):
                assert abs(y['beta']-y['newshare']*y['new_beta']-(1-y['newshare'])*y['old_beta'])<1.e-7
            y['diff_sib']=y['sib_p']-y['beta']
            y['check_ss']=y['sib_ss']/(4*n*y['gam_var'])
        if not closed:
            m=y['entry_rate']
            f=y.get('back_rate',0)
            assert abs(y['source_fraction']*(1-m-f)-p[t+1]['source_fraction'])<1.e-8
            for z in ('G','P'):
                assert abs(y['gap'+z]-(1-m-f)*y['stay_'+z]-m*y['cross_'+z]-f*y.get('back_'+z,0))<1.e-8
            y['drift_G']=p[t+1]['A_G']-p[t+1]['B_G']-y['stay_G']
            if t and 'back_rate' not in y:
                b=np.array([x['entry_rate']*x['source_fraction'] for x in p[:t]])[::-1]
                g=np.array([x['cross_G'] for x in p[:t]])[::-1]
                w=weights[:t]*b
                y['entry_pred']=float(w@g/w.sum())
                y['pred_error']=y['beta']-y['entry_pred']
                y['entry_new']=w[0]/w.sum()
                y['entry_resid']=y['newshare']-y['entry_new']
                y['entry_gap']=float(b@g/b.sum())
                y['balance']=y['source_fraction']*y['gapG']+(1-y['source_fraction'])*y['entry_gap']-p[0]['gapG']
    # Missing matches in common pool late in the simulation are structural.
    return p
def combine(folder):
    out=[];data=[]
    for i,(name,m,mode,n,sex,q,count) in enumerate(CELLS):
        files=sorted(folder.glob(name+'-*.tsv'))
        assert files==[folder/f'{name}-{j:03}.tsv' for j in range(count)],(name,len(files))
        if len(files)<2:continue
        L,dist,K,r=kernel(m)
        ages=age_weights(K,r)
        pop=[verify(read(f),mode in ['pulse','common','bridge'],sex,n,ages) for f in files]
        keys=sorted({k for seq in pop for row in seq for k in row if k!='adult'})
        if name=='bridge':
            for x,file in zip(pop,files):
                paired=read(folder/file.name.replace('bridge-','flow-'))
                for field in ['beta','local','C','T','D']:
                    assert x[1][field]==paired[1][field]
                for u,v in zip(x,paired):
                    u['paired']=u['beta']-v['beta']
            keys.append('paired')
        for t in range(21):
            z=dict(cell=name,adult=t,n=n,reps=len(files))
            for k in keys:
                a=[x[t].get(k,math.nan) for x in pop]
                z[k],z[k+'_se']=meanse(a)
                z[k+'_n']=sum(math.isfinite(e) for e in a)
            out.append(z)
        for k in range(len(pop)):
            for t in [0,1,2,4,9,14,19,20]:
                a=pop[k][t]
                data.append(dict(cell=name,seed=980203+(0 if mode=='bridge' else 10000*i)+int(files[k].stem.rsplit('-',1)[-1]),adult=t,**{key:a.get(key,math.nan) for key in keys}))
        z=out[-2]
        print(name,len(files),*[f"{k}={z[k]:.4f}({z[k+'_se']:.4f})" for k in ['local','beta','wedge','newshare','C','T','D','sib_p']],f"gap20={out[-1]['gapG']:.4f}")
    fields=sorted({k for row in out for k in row})
    fields=['cell','adult','n','reps']+[k for k in fields if k not in ('cell','adult','n','reps')]
    save('summary.tsv',[{k:row.get(k,math.nan) for k in fields} for row in out])
    fields=['cell','seed','adult']+sorted({k for row in data for k in row}-{ 'cell','seed','adult'})
    save('replicates.tsv',[{k:row.get(k,math.nan) for k in fields} for row in data])
    return {(row['cell'],row['adult']):row for row in out}

def reconstruct(out):
    predictions=[];distbins=[];age=[]; maps=[]
    for label,name in [('previous','toy'),('joint','human'),('pulse','human'),('flow','human')]:
        L,d,K,r=kernel(name)
        S=K.sum();wa=age_weights(K,r)
        if label in ('previous','joint'):
            maps.append(dict(grid=name,L=L,K_sum=S,F1_gam_sd=math.sqrt(S)/(4*L),relative_off_diag=1-L/S))
            age.extend([dict(grid=name,age=a,relative=v/wa[0]) for a,v in enumerate(wa)])
        caa=np.full_like(K,.25); cau=np.zeros_like(K)
        if label=='previous':
            rows=[x for x in read(OUT/'previous.tsv') if x['mode']=='both']
            rows=[dict(local=x['local_gap'],gam_var=x['var_gamete'],beta=x['transmission_target']) for x in rows]
        else:
            if (label,19) not in out:continue
            rows=[out[label,t] for t in range(1,20)]
        # Equally weighted trans moment across positions. Inputs are the local slope and exact
        # segregation variance. The observed transmission numerator never enters the reconstruction.
        m=rows[0]['gam_var']*16*L*L/S
        delta=1-rows[0]['local']
        for t,x in enumerate(rows,1):
            D=8*L*L*x['gam_var']
            taa=(K@caa-D)/S; tau=(1-x['local'])*(.25-taa)
            parts=K*(cau-tau)/D
            predicted=1+parts.sum()
            pulse=1-delta if t==1 else 1+K@(r*m*delta/2*(1-r)**(t-2))/(K@((.25-r*m/2)*(1-r)**(t-2)))
            predictions.append(dict(cell=label,child=t+1,local=x['local'],moment_prediction=predicted,observed=x['beta'],
                                    error=predicted-x['beta'],cis=K@cau/S,trans=tau,den=D/S,
                                    diag=parts[d==0].sum(),off=parts[d!=0].sum(),pulse_if_random=pulse))
            if t==19:
                edges=[0,1.e-12,.05,.10,.20,.50,1,math.inf]
                for j in range(len(edges)-1):
                    mask=(d>=edges[j])&(d<edges[j+1])
                    distbins.append(dict(cell=label,bin=j,contribution=parts[mask].sum()))
            caa+=r*(taa-caa);cau+=r*(tau-cau)
    save('reconstruct.tsv',predictions);save('map_effect.tsv',maps)
    save('age.tsv',age);save('distance.tsv',distbins)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scratch',required=True,type=Path)
    args=p.parse_args()
    reconstruct(combine(args.scratch))
