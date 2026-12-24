"""Distribution-specific benchmarks for the e-products. No trajectories or archive inputs."""
from pathlib import Path
import math,csv
import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp
from scipy.stats import binom
F=np.array([.25,.5,.75,.95])
def le(x,q,lo,hi,sgn):
    b=(x[...,None]-q)/(q-lo) if sgn>0 else (q-x[...,None])/(hi-q)
    return (logsumexp(np.log1p(F*b).sum(axis=-2),axis=-1)-math.log(len(F)))
def numer(k,n,a,b,q,lo,hi,sgn):
    term=lambda x: np.log1p(F*((x-q)/(q-lo) if sgn>0 else (q-x)/(hi-q)))
    return logsumexp((n-k[:,None])*term(a)+k[:,None]*term(b),axis=1)-math.log(len(F))
def report():
    rows=[]
    n=192
    k=np.arange(n+1)
    for name,q,lo,hi,direction,examples in [
        ("below",.2,0,1,-1,[0.,.2,.12,.15,.16,.17,.18,.19,.30]),
        ("contrast",0,-1,1,1,[0.,.02,.03,.04,.05,.06,.07,.08,.09]),
        ("binary",.05,0,1,1,[0.,.05,.054,.055,.06,.07,.10,.15]),
        ("equivalent",.20,0,1,0,[.15,.17,.18,.19,.2,.21,.22,.23,.24,.25])]:
        for rad in (.01,.05,.15):
            for mu in examples:
                a=max(lo,mu-rad);b=min(hi,mu+rad)
                if a>=mu or b<=mu:continue
                p=(mu-a)/(b-a)
                if direction:
                    score=numer(k,n,a,b,q,lo,hi,direction)
                else:
                    score=np.minimum(numer(k,n,a,b,.15,lo,hi,1),numer(k,n,a,b,.25,lo,hi,-1))
                assert np.allclose(score[[0,-1]], [
                    le(np.full(n,x),q,lo,hi,direction) if direction else
                    min(le(np.full(n,x),.15,lo,hi,1),le(np.full(n,x),.25,lo,hi,-1)) for x in [a,b]])
                rows.append(dict(task=name,halfwidth=rad,mean=mu,N=n,point0=a,point1=b,prob1=p,
                            power160=binom.pmf(k,n,p)[score>=math.log(160)].sum(),
                            power720=binom.pmf(k,n,p)[score>=math.log(720)].sum()))
        if direction:
            fun=lambda y:le(np.full(n,y),q,lo,hi,direction)-math.log(160)
            print(name,'constant boundary',brentq(fun,lo,hi))
    for r in rows:
        if r['halfwidth']==.05 and r['mean'] in (.17,.16,.03,.04,.054,.055,.2,.25):
            print(r['task'],r['mean'],r['power160'])
    with Path('checks/orbit_power.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
if __name__=='__main__':report()
