"""Exploratory monotonicity check. Exact generator, finite-precision uniformization.
This does not test a prespecified ensemble and cannot prove a universal theorem.
"""
from pathlib import Path
from itertools import combinations,permutations,product
from scipy.sparse import csr_matrix
from scipy.stats import poisson
import csv,time,math,sys
import numpy as np
def make(n):
    states=list(permutations(range(n)));index={s:i for i,s in enumerate(states)}
    edges=list(combinations(range(n),2))
    swaps=[]
    for a,b in edges:
        t=np.arange(n);t[a]=b;t[b]=a
        swaps.append([index[tuple(s[i] for i in t)] for s in states])
    swaps=np.asarray(swaps).T
    N=len(states)
    rr=np.arange(N+1)*len(edges)
    J=csr_matrix((np.ones(swaps.size),swaps.ravel(),rr),shape=(N,N))
    fixed=np.asarray(states)==np.arange(n)
    bins=np.array([sum((2**i)*int(y) for i,y in enumerate(row)) for row in fixed])
    labels=[];queries=[]
    mask=(np.arange(2**n)[:,None]>>np.arange(n))%2
    for b in range(1,2**n):
        cnt=mask@mask[b]
        for l in range(1,mask[b].sum()+1):
            labels.append((b,l));queries.append(cnt>=l)
    return J,bins,np.array(queries,dtype=float),labels,edges
def cases(n,m):
    edges=list(combinations(range(n),2));rng=np.random.default_rng([620482,n])
    for i in range(m):
        d=np.arange(n);rng.shuffle(d)
        # Draw a connected backbone and more edges independently. Exponents only shape weights.
        w=np.zeros((n,n))
        for k in range(1,n):w[d[k],d[rng.integers(k)]]=1
        w=np.maximum(w,w.T)
        r=[.1,.4,.8,1.][i%4]
        y=[(rng.integers(1,26) if i%8<4 else rng.choice([1,5,20,100]))
           if w[e] or rng.random()<r else 0 for e in edges]
        if i==0:y=[1]*len(edges)
        yield np.array(y)
def scan(n,m):
    J,bins,Q,labels,edges=make(n)
    d=len(edges);N=math.factorial(n)
    ticks=np.geomspace(.002,180,65)
    maxp=328
    pmf=poisson.pmf(np.arange(maxp),ticks[:,None])
    assert poisson.sf(maxp-1,ticks.max())<1.e-19
    P=np.zeros((maxp,2**n));best=-np.inf;total=0;exceed=0
    errs=[]
    for i,a in enumerate(cases(n,m)):
        J.data[:]=np.tile(a/a.sum(),N)
        v=np.zeros(N);v[0]=1
        for k in range(maxp):
            w=J@v
            P[k]=np.bincount(bins,weights=w-v,minlength=2**n)
            v=w
        df=(pmf@P)@Q.T
        # Cross-check all singleton tails using the one-particle generator.
        L=np.zeros((n,n))
        for r,(u,z) in zip(a/a.sum(),edges):
            L[u,u]+=r;L[z,z]+=r;L[u,z]-=r;L[z,u]-=r
        e,M=np.linalg.eigh(L)
        ref=(-e*np.exp(-np.outer(ticks,e)))@((M*M).T)
        errs.append(float(np.max(abs(df[:,[labels.index((1<<j,1)) for j in range(n)]]-ref))))
        assert errs[-1]<2.e-12
        if i==0:
            if n==3:
                t=ticks # per-edge rate 1/3
                expected=2*(np.exp(-2*t)-np.exp(-t))/3
                assert np.allclose(df[:,labels.index((7,1))],expected)
        k,j=np.unravel_index(np.argmax(df),df.shape)
        if df[k,j]>best:
            witness=(i,ticks[k],*labels[j],'-'.join(map(str,a)))
            best=df[k,j]
        total+=df.size;exceed+=np.sum(df>1.e-10)
    return dict(n=n,graphs=m,points=total,max_derivative=best,winner=str(witness),exceed=exceed,
                singleton_error=max(errs))
def run():
    t=time.monotonic()
    rows=[]
    for n,m in [(3,32),(4,800),(5,650),(6,150),(7,24)]:
        row=scan(n,m);print(row,round(time.monotonic()-t,1));rows.append(row)
    with Path('checks/stochastic_order.csv').open('w') as f:
        q=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');q.writeheader();q.writerows(rows)
if __name__=='__main__':run()
