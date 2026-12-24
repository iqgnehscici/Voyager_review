"""Exploratory R523 only. Recompute slack on the 96 already exposed design tables.
Retain the original decomposition, try rotations of each cycle, and allocate the risk
equally per sweep. No optimization of the number of cycles or re-selection of targets.
"""
from pivot import *
from functools import lru_cache
@lru_cache(None)
def slack(m,R):
    v=np.arange(m)
    def cost(M):return binom.cdf(v,v+M,.5).sum()
    lo=m-1;hi=m
    while cost(hi)>.01/R:hi*=2
    while hi>lo+1:
        j=(hi+lo)//2
        if cost(j)<=.01/R:hi=j
        else:lo=j
    return hi-m,cost(hi)
def solve(r):
    x=np.fromstring(r['target'],sep=' ',dtype=int).reshape(3,3);n=int(r['n'])
    cyc=decompose(x);R=sum(len(l)-1 for l,m in cyc)
    required=n-np.diag(x)
    extra=np.zeros((len(cyc),3),dtype=int)
    err=0
    for i,(v,m) in enumerate(cyc):
        a,b=slack(m,R);err+=b*(len(v)-1);extra[i,v]=a
    assert err<=.0100000000001
    def score(v0):
        ex=extra.copy()
        ex[np.arange(len(v0)),v0]=0
        return max(required+ex.sum(0))
    piv=tuple(c[0] for c,v in cyc)
    a,b=min((score(v),v) for v in it.product(*(l for l,m in cyc)))
    return dict(n=n,rep=r['rep'],locked_max=int(r['max_budget']),optimized_union=err,
                fixed_pivot=score(piv),rotated=a,pivots=''.join(map(str,b)),feasible=a<=n)
if __name__=='__main__':
    with open(tricolor.OUT/'reserve.csv') as f:
        out=[solve(r) for r in csv.DictReader(f) if int(r['rep'])>=0]
    write('reserve_extra.csv',out)
    print({n:([int(sum(r[q]<=n for r in out if r['n']==n)) for q in ('locked_max','fixed_pivot','rotated')]) for n in [30,90,300,900]})
