"""Exploratory only. Find small cooperative counterexamples in a development set.
Works in a basis of the centered exterior square. A discrete screen is not proof.
"""
import itertools as it, json, sys, math, time
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.linalg import helmert
from collections import Counter
@lru_cache(None)
def pairs(n):
    return np.array(list(it.combinations(range(n),2))).T
def wedge(x,y):
    i,j=pairs(x.shape[-1])
    return x[...,i]*y[...,j]-x[...,j]*y[...,i]
def lifts(n,faces):
    w=helmert(n).T
    i,j=pairs(n)
    v=w[i]-w[j]
    a,b=pairs(n-1)
    basis=np.zeros((len(a),n-1,n-1))
    basis[np.arange(len(a)),a,b]=1
    basis[np.arange(len(a)),b,a]=-1
    # contraction with the edge vectors in a centered basis
    c=basis@v.T
    L=np.einsum('ake,bke->eab',c,c)
    U=np.stack([wedge(w[i]-w[k],w[j]-w[k])/np.sqrt(3) for i,j,k in faces])
    C=6*np.einsum('fa,fb->fab',U,U)
    F=np.stack([np.array([(a in f) and (b in f) for a,b in zip(i,j)],float) for f in faces])
    return w,L,U,C,F
def hardprofiles(n,w):
    Z=[];parts=[]
    for rest in it.product(range(3),repeat=n-1):
        p=(0,)+rest
        if len(set(p))<3 or p.index(1)>p.index(2):continue
        regs=np.eye(3)[list(p)]
        a,b,c=regs.T@w/regs.sum(0)[:,None]
        z=wedge(a-c,b-c)
        Z.append(z/np.linalg.norm(z));parts.append(''.join(map(str,p)))
    return np.stack(Z),parts
def intensity(rng,k,n,F):
    g=np.exp(rng.uniform(-3.1,1.6,(k,2)))
    u=rng.random((k,1))
    g[:,1]=np.where(u[:,0]<.2,g[:,0],g[:,1])
    res=np.exp(rng.uniform(-4.0,2.4,(k,n*(n-1)//2)))
    res*=rng.random(res.shape)<(rng.random((k,1))*.75+.2)
    res*=np.where(F.sum(axis=0)==0,1,rng.random(res.shape)<.45)
    return res+g@F,g
def development(n,style,steps=100,k=320,seed=20831):
    faces=[(0,1,2), (0,1,3) if style=='edge' else (0,3,4) if style=='site' else (3,4,5)]
    w,L,U,C,F=lifts(n,faces)
    Z,parts=hardprofiles(n,w)
    rng=np.random.default_rng(seed+100*n+('edge','site','none').index(style))
    counts=Counter()
    best={};results=[]
    start=time.perf_counter()
    def hist(lam,V,z=Z):
        return np.sum((z@V)**2*np.exp(-lam)[:,None,:],axis=-1)
    for j in range(steps):
        rates,g=intensity(rng,k,n,F)
        A=np.einsum('ke,eab->kab',rates,L)
        H=A-np.einsum('kf,fab->kab',g,C)
        e,V=np.linalg.eigh(A)
        p0=hist(e,V)
        X=hist(*np.linalg.eigh(H))-p0
        r,c=np.nonzero(X< -1.e-10)
        counts['all']+=X.size;counts['joint_neg']+=len(r)
        if not len(r):continue
        J=np.unique(r)
        X1=hist(*np.linalg.eigh(A[J]-g[J,0,None,None]*C[0]))-p0[J]
        X2=hist(*np.linalg.eigh(A[J]-g[J,1,None,None]*C[1]))-p0[J]
        lives=J[0]*0+np.searchsorted(J,r)
        x1,x2=X1[lives,c],X2[lives,c]
        ok=(x1>1e-10)&(x2>1e-10)
        r,c,x1,x2=r[ok],c[ok],x1[ok],x2[ok]
        counts['singly_positive']+=len(r)
        if not len(r): continue
        # a_i(s) magnitude. Factor out the slowest exponential.
        coeff=(U@V[r])*np.einsum('bi,bij->bj',Z[c],V[r])[:,None,:]
        grid=np.r_[0,np.geomspace(.0001,1,27)]
        curve=coeff@np.exp(-(e[r]-e[r,:1])[:,:,None]*grid)
        one=((curve.max(axis=-1)<1e-11)|(curve.min(axis=-1)>-1e-11)).all(axis=1)
        counts['one_signed_grid']+=one.sum().item()
        for cat,flag in [('final',np.ones_like(one)),('one',one)]:
            if not np.any(flag):continue
            m=np.minimum.reduce([x1,x2,-X[r,c]])
            i=np.argmax(m*flag)
            if m[i]>best.get(cat,0):
                best[cat]=float(m[i])
                row=dict(margin=float(m[i]),criterion=cat,n=n,P=parts[c[i]],W=rates[r[i]].tolist(),g=g[r[i]].tolist(),faces=faces,x=[float(z) for z in (x1[i],x2[i],X[r[i],c[i]])],grid_one=bool(one[i]))
                results.append(row)
                if cat=='one' or len(results)==1: print(json.dumps(row),flush=True)
    target=Path('results')/f'dev_{n}_{style}.json'
    target.write_text(json.dumps(dict(counts=dict(counts),best=best,runs=steps,samples=k,seed=seed,updates=results),indent=2)+'\n')
    print(n,style,counts,best,'wall',round(time.perf_counter()-start,2),flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:
        for n,kind,repeat,size in [(4,'edge',500,1000),(5,'edge',260,360),(5,'site',260,360),(6,'edge',220,175),(6,'site',220,175),(6,'none',180,175),(7,'edge',90,128),(7,'site',90,128),(7,'none',90,128)]:
            development(n,kind,repeat,size)
    else:
        development(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),int(sys.argv[4]))

