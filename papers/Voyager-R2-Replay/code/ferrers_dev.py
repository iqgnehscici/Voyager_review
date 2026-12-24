"""Exploratory search for failure of diagonal-difference real roots."""
from itertools import combinations
import numpy as np
from echo_core import dump
def check(n,R=3000):
    N=3*n
    c=np.arange(N)%3
    states=[]
    for s in combinations(range(N),n):
        for t in combinations([i for i in range(N) if i not in s],n):
            z=np.full(N,2)
            z[list(s)]=0;z[list(t)]=1
            states.append(z)
    states=np.array(states)
    a=(states+0*(3**np.arange(N)))@(3**np.arange(N))
    loc=np.full(3**N,-1)
    loc[a]=np.arange(len(a))
    idx=[loc[a+(3**j-3**i)*(states[:,i]-states[:,j])] for i,j in combinations(range(N),2)]
    st=loc[c@(3**np.arange(N))]
    f=n+((states==0)&(c==0)).sum(1)-((states==1)&(c==1)).sum(1)
    out=[]
    rng=np.random.default_rng(9272+n)
    for mode in ['pal','gen']:
        bad=0;worst=0;example=None
        for r in range(R):
            m=rng.integers(3,N*2+5)
            order=rng.integers(0,len(idx),m);q=rng.uniform(.001,.5,m)
            if r%2:q[:]=.5
            p=np.zeros(len(states));p[st]=1
            pairs=list(zip(order,q))
            if mode=='pal':pairs+=pairs[::-1]
            for j,v in pairs:p+=(p[idx[j]]-p)*v
            prob=np.bincount(f,p)
            x=np.roots(prob)
            d=(abs(x.imag)/(1+abs(x))).max(initial=0)
            if d>1e-4:bad+=1
            if d>worst:
                example=dict(edges=list(map(int,order)),probs=q.tolist(),coeff=prob.tolist(),roots=list(map(str,x)))
                worst=d
        print(n,mode,bad,R,worst)
        out.append(dict(n=n,mode=mode,count=bad,R=R,worst=worst,example=example))
    return out
if __name__=='__main__':
    dump('ferrers_search',[x for n in (1,2,3) for x in check(n)])

