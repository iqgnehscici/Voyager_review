"""Controlled tests with no access to the molecular results."""
import itertools as it
import json
import numpy as np
from scipy.spatial.distance import cdist
from clock_statistics import *

def test():
    rng=np.random.default_rng(987665)
    # Known pure swap, co-clock with very high variance, two disjoint clocks.
    n=48;m=24;L=15.
    x=np.vstack([rng.uniform([0,0,0],[7,7,7],size=(24,3)),rng.uniform([8,8,8],[14,14,14],size=(24,3))])
    u=np.arange(n)
    Z=np.tile(u,(m,1))
    Z[1::2]=u^1
    h,mu=mutual(Z)
    cdict=moments(h,mu)
    assert abs(cdict['chi']-n*m/(4*(m-1)))<1.e-12
    assert abs(cdict['B']-.5)<1.e-12
    rows,el=clockstats(x,L,Z,h,mu,'050',5,True)
    assert max(row['D'] for row in rows)==0 and el['order'].max()<=1.e-12
    assert max(row['rk1'] for row in rows)<0
    a=cdict
    Z[:,:24]=Z[::-1,:24].copy()
    h,mu=mutual(Z);co=moments(h,mu)
    rows,el=clockstats(x,L,Z,h,mu,'050',5,True)
    assert co['chi']==0. and rows[-2]['gapw']>0 and el['order'].max()>1
    assert max(row['rk1'] for row in rows)<0
    # Synthetic exact two-replica population checks: noisy pairwise transposition plus independent loss.
    p0=np.array(list(it.product([0,1],repeat=6)))
    zs=[]
    for row in p0:
        z=np.arange(4)
        if row[0]:z[[0,1]]=z[[1,0]]
        if row[1]:z[z<3]=np.array([0,2,1])[z[z<3]]
        z[row[2:].astype(bool)]=-1
        zs.append(z)
    Z=np.array(zs)
    g,mm=mutual(Z)
    J=np.eye(5)[Z][:,:,:4]
    C=np.cov(g.T,ddof=0)
    mult=(J*J.swapaxes(1,2)).mean(0)-J.mean(0)*J.mean(0).T
    assert np.max(abs(C-mult))<1.e-12
    # Compare against literal site pairs for a random record incl losses and non-injectivity.
    n=90;M=24;T=5;L=15.
    x=rng.uniform(-18,24,size=(n,3));d=x[:,None]-x[None,:];d-=L*np.rint(d/L)
    dm=np.linalg.norm(d,axis=-1)
    H=rng.integers(-1,n,size=(T,M,n),dtype=np.int16)
    dis=rng.random(H.shape)<.4
    H[dis]=np.broadcast_to(np.arange(n),H.shape)[dis]
    rr,sh,hh=moments_all(x,L,H)
    for t,Z in enumerate(H):
        h,mu=hh[t];I=np.cov(h.T)
        P=np.eye(n+1)[Z][:,:,:n]
        mu0=(P*P.swapaxes(1,2)).mean(0)
        recov=(mu0-P.mean(0)*P.mean(0).T)*M/(M-1)
        for j,(lo,hi) in enumerate(zip([0,1,2,4,6,L/2],[1,2,4,6,L/2,np.inf])):
            b=(lo<=dm)&(dm<hi)&~np.eye(n,dtype=bool)
            r=sh[6*t+j]
            assert r['ordered']==b.sum()
            for v,ans in zip([I,mu0,recov],['cov','raw','rec']):
                assert abs(r[ans]-v[b].sum()/n)<1.e-12
    A,F,s=edge_sums(x,L,h,Z,mu)
    assert abs(F[np.triu_indices(M,1)].mean()-rr[-1]['G2'])<1.e-12
    assert s==1+(dm<2).sum()/(2*n)
    assert np.array_equal(A.toarray(),(dm<2))
    logs=fixedbets(x,L,Z,h,mu,'050',1,0,True)
    P=matchings(M,'050',1,0)
    e=0.
    for p in P:
        e+=np.prod([1+.5*((h[i].sum()-h[j].sum())**2-((h[i]-h[j])**2).sum()-mu[i].sum()-mu[j].sum())/(2*n) for i,j in p])/NZ
    assert abs(logs['fixed'][0,1]-np.log(e))<1.e-12
    for q in np.r_[np.linspace(0,1,102),h.mean(1)]:
        v=(h.sum(1)-n*q)**2/n+q*q-(h+mu).mean(1)
        assert np.all(np.log1p(v[:,None]*LAM).sum(0)>=logs['fixed'][-1]-1.e-10)
    ro,el=clockstats(x,L,Z,h,mu,'050',1,True)
    for a1,d in enumerate([2,4,8]):
        ids=grid(x,L,d);Y=cells(h,ids);cm=within(Z,mu,ids)
        for j,m in enumerate((6,12,24)):
            P=clockmatch(M,'050',1,m);vals=[]
            for p in P:
                t=[]
                for g in p:
                    W=np.cov(Y[g].T);ig=h[g].var(0,ddof=1).sum()+cm[g].mean()
                    t.append([(np.linalg.eigvalsh(W)[:-r].sum()-ig)/n for r in (1,2)])
                vals.append(np.prod(1+(m-1)/m*np.array(t)[:,:,None]*LAM,axis=0))
            assert np.max(abs(np.log(np.mean(vals,0))-el['rank'][:,a1,j]))<1.e-10
    # Exact shape tests at maximal launch word size.
    for m in (8,30,32):
        Z=rng.integers(-1,n,size=(m,n))
        Z[0:2]=np.arange(n)
        Z[-1]=np.arange(n)
        moments_all(x,L,Z[None])
    print(json.dumps(dict(passed=True,global_clock=a,opposing_clocks=co,enumerated=len(p0),
        shell_pairs=n*(n-1)//2,rank_mixtures=3*3*2*4,seed=987665),indent=2))
if __name__=='__main__':test()

