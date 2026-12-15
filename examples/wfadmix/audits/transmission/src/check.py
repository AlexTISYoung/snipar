"""Independent summary and paired-history checks. Requires only the Python standard library."""
from pathlib import Path
import csv,statistics,math
from run import CELLS,ROOT

def load(name):
    with (ROOT/'results'/name).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))
def same(x,y,tol=1e-8):
    assert abs(float(x)-float(y))<tol,(x,y)
s={(a['cell'],int(a['adult'])):a for a in load('summary.tsv')}
slices=load('replicates.tsv')
times=[0,1,2,4,9,14,19,20]
assert len(s)==len(CELLS)*21 and len(slices)==sum(e[-1] for e in CELLS)*len(times)
for i,(cell,grid,mode,n,sex,q,count) in enumerate(CELLS):
    sample=[a for a in slices if a['cell']==cell]
    base=980203+(0 if mode=='bridge' else 10000*i)
    for t in times:
        z=[a for a in sample if int(a['adult'])==t]
        assert sorted(int(a['seed']) for a in z)==list(range(base,base+count))
        for key in ['gapG','gapP','A_G','B_G','source_fraction','cross_G','beta','local','wedge','C','T','D','newshare','paired']:
            values=[float(a[key]) for a in z if math.isfinite(float(a[key]))]
            if len(values)<2: continue
            same(s[cell,t][key],statistics.mean(values))
            same(s[cell,t][key+'_se'],statistics.stdev(values)/math.sqrt(len(values)))
        if not 1<=t<=19: continue
        for a in z:
            same(a['beta'],1+(float(a['C'])-float(a['T']))/float(a['D']))
            same(a['wedge'],float(a['beta'])-float(a['local']))
            if not a['entry_rate']=='nan' and mode not in ['common','bridge','pulse']:
                m=float(a['entry_rate'])
                b=float(a['back_rate']) if mode=='back' else 0
                x=b*float(a['back_G']) if b else 0
                same(a['gapG'],m*float(a['cross_G'])+x+(1-m-b)*float(a['stay_G']))
for z in slices:
    if z['cell']!='bridge' or int(z['adult']) not in (1,19): continue
    p=next(v for v in slices if v['cell']=='flow' and v['seed']==z['seed'] and v['adult']==z['adult'])
    same(z['paired'],float(z['beta'])-float(p['beta']))
    if z['adult']=='1':same(z['paired'],0)
for c in ['flow','joint','entry']:
    same(s[c,19]['check_ss'],1,.025)
for c in ['joint','previous']:
    rec=[x for x in load('reconstruct.tsv') if x['cell']==c and x['child']=='20'][0]
    bins=[float(x['contribution']) for x in load('distance.tsv') if x['cell']==c]
    same(rec['moment_prediction'],1+sum(bins))
for r in (0,.01,.1,.25,.5):
    for q in (0,.5,.75,.9,1):
        cis=0
        for t in range(1,20):
            rhs=(t*r-1)*(1-r)**(t-2) if q==1-r else (r*(1-r)**(t-1)-(1-q)*q**(t-1))/(1-r-q)
            same(cis-q**(t-1),rhs)
            cis+=r*(q**(t-1)-cis)
print('Verified',len(CELLS),'settings,',len(slices),'replicate snapshots, paired branches and theory identities.')
