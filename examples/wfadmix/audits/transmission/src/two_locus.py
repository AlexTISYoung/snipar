"""Exact two-locus calculation with rational probabilities and no numerical integration."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product

a_plus=(1,F(1,2)); a_minus=(1,F(-1,2)); b_plus=(0,F(1,2)); b_minus=(0,F(-1,2))

def value(allele):
    return allele[0] - F(1,2) + allele[1]

def genetic(hap):
    return sum(map(value,hap))/2

def phenotype(parent):
    return sum(map(genetic,parent))/2

def x(hap):
    return F(hap[0][0]+hap[1][0],2)

def founder_gametes(allele):
    return (allele,allele)

def gametes(parent,r):
    a,b=parent
    probs=defaultdict(F)
    for p,q in [(a,b),(b,a)]:
        probs[p]+=(1-r)/2
        probs[(p[0],q[1])]+=r/2
    return probs

def simple(m):
    assert 0<m<=F(1,2)
    # All founder unions are matched perfectly on phenotype.
    pairs={(a_plus,a_plus):F(1,4),(a_minus,a_minus):F(1,4)-m/2,
           (a_minus,b_plus):m,(b_plus,b_plus):F(1,4)-m/2,(b_minus,b_minus):F(1,4)}
    assert all(value(a)==value(b) for a,b in pairs)
    return {(founder_gametes(a),founder_gametes(b)):p for (a,b),p in pairs.items()}

def breed(f,theta,r):
    # theta of the population is paired within phenotype class, the rest at random.
    by_p=defaultdict(F)
    for genotype,prob in f.items():
        by_p[phenotype(genotype)]+=prob
    child=defaultdict(F)
    margins=defaultdict(F)
    for (u,pu),(v,pv) in product(f.items(),repeat=2):
        prob=pu*pv*((1-theta)+theta*(phenotype(u)==phenotype(v))/by_p[phenotype(u)])
        margins[u]+=prob
        if prob==0: continue
        for (h,ph),(k,pk) in product(gametes(u,r).items(),gametes(v,r).items()):
            child[h,k]+=prob*ph*pk
    assert sum(child.values())==1
    assert dict(margins)==f
    return child

def slopes(f,r):
    # Compute transmission slope by direct enumeration of gamete fractions.
    local_num=local_den=num=den=source_gap=F(0)
    for parent,w in f.items():
        for a,b in zip(*parent):
            local_num+=w*(a[0]-b[0])*(value(a)-value(b))
            local_den+=w*(a[0]-b[0])**2
            source_gap+=w*((2*a[0]-1)*value(a)+(2*b[0]-1)*value(b))/2
        for h,p in gametes(parent,r).items():
            dx=x(h)-(x(parent[0])+x(parent[1]))/2
            dg=genetic(h)-phenotype(parent)
            num+=w*p*dx*dg
            den+=w*p*dx*dx
    assert source_gap==1
    return (local_num/local_den,num/den)

if __name__=='__main__':
    for m in (F(1,4), F(1,100)):
        f1=simple(m)
        for r in (F(0),F(1,4),F(1,2)):
            k=1-2*r
            assert slopes(f1,r)==(0,0)
            for theta in (F(0),m/6,m/3,F(1,4),F(1)):
                f2=breed(f1,theta,r)
                local,target=slopes(f2,r)
                assert local==1-theta/(2-theta)
                assert target==1+(2*k*r*m-(1+k)*theta/2)/((1+k)*(1-theta/2)-2*k*r*m)
                print(f'm={m}, r={r}, theta={theta}: local={local}, K={target}')
