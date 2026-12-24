"""Protocol 15 exploratory only. No hypothesis tests, no threshold fitting."""
import json
import numpy as np
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix,diags,eye
from scipy.stats import chi
import pandas as pd
from glass_analyze import ka,g4raw
from glass_md import start,path
from glass_inputs import cases
from g4_fetch import g4ids
from g4_run import target
dest=Path('results/exploratory')
dest.mkdir(exist_ok=True,parents=True)
def adj(x,L):
    n=len(x)
    radius=1.64*L/n**(1/3)
    ii,jj=cKDTree(x%L,boxsize=L).query_pairs(radius,output_type='ndarray').T
    A=csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(n,n))
    A=A+A.T
    d=np.array(A.sum(1)).ravel()
    assert d.min()>0 and A.diagonal().max()==0
    W=diags(1/d)@A
    P=eye(n)-W
    assert abs(P@np.ones(n)).max()<1.e-12
    phase=np.exp(2j*np.pi*x/L)
    gain=abs(P@phase)
    G=(P@P.T).tocsr()
    sd=np.sqrt(1+1/d)
    assert np.max(abs(G.diagonal()-sd**2))<1.e-12
    R=diags(1/sd)@G@diags(1/sd)
    R.setdiag(0.);R.eliminate_zeros()
    q=chi.cdf(1.5/sd,3)
    rec=dict(L=L,radius=radius,mean=d.mean(),low=d.min(),high=d.max(),
             harmonic_rms=np.sqrt(np.mean(gain**2)),harmonic_max=gain.max(),
             iid_eqQ=chi.cdf(1.5,3),iid_filteredQ=q.mean(),iid_filteredI=np.mean(q*(1-q)),
             iid_excess_ceiling=np.sum(R.data**2)/(4*n),
             iid_cormax=abs(R.data).max())
    return rec,P
def report(h,xx,L):
    r,k=h.shape
    a,b=np.triu_indices(r,1)
    X=h[a].astype(int)-h[b].astype(int)
    s=(X*X).sum(1)
    v=h.sum(1).var(ddof=1)/k
    I=h.var(0,ddof=1).mean()
    assert abs(s.mean()-2*k*I)<1.e-8
    for d in [-1,8,4,2,1]:
        if d==-1:
            D=np.minimum((X>0).sum(1),(X<0).sum(1))
        else:
            ijk=np.floor(xx%L*d/L).astype(int)
            lab=np.ravel_multi_index(ijk.T,(d,d,d))
            Y=np.array([np.bincount(lab,weights=y,minlength=d**3) for y in h])
            delta=Y[a]-Y[b]
            D=np.minimum((np.maximum(delta,0)**2).sum(1),(np.minimum(delta,0)**2).sum(1))
        yield dict(d=d,Q=h.mean(),chi=v,I=I,D=D.mean(),S=s.mean(),
              ratio=D.mean()/s.mean() if s.mean()>0 else np.nan)
def records(g,k):
    x,ty,L,_=start('050',k)
    if g==2:
        xx,L0,_,H,_,aux=ka(g,'050',k)
        assert L0==L and np.array_equal(x,xx)
        a=[]
        for b in range(24):
            with np.load(path(('050',k,b,1))) as f:
                assert f['step'][-1]==3600
                a.append(f['X'][-1])
        inputs=[('raw',np.array(a)-x,H[-1])]
    else:
        _,xx,L0,_,records=g4raw(k)
        assert L0==L and np.array_equal(x,xx)
        a=[]
        for b in range(24):
            with np.load(target(k,b)) as f:a.append(f['raw'])
        iid=.2*np.random.default_rng([620432,50,k,0]).normal(size=(24,len(x),3))
        phi=2*np.pi*np.roll(x,-1,axis=-1)/L
        w=.2*np.random.default_rng([620432,50,k,1]).normal(size=(24,2,1,3))
        waves=w[:,0]*np.cos(phi)+w[:,1]*np.sin(phi)
        inputs=[('raw',np.array(a)-x,records['raw']),('iid',iid,records['iid']),('waves',waves,records['waves'])]
    return x,L,inputs
def main():
    rows=[];acts=[]
    for g,indices in [(2,cases('050',2)),(4,g4ids)]:
        for k in indices:
            x,L,inputs=records(g,k)
            n=len(x)
            desc,P=adj(x,L)
            acts.append(dict(g=g,id=k,**desc))
            for si,(src,u,z) in enumerate(inputs):
                h0=np.linalg.norm(u,axis=-1)<=.3
                assert np.array_equal(h0,z==np.arange(n))
                rng=np.random.default_rng([620457,g,k,si])
                mix=np.stack([rng.permutation(24) for _ in range(n)]).T
                m=u[mix,np.arange(n),:]
                for shuffle,V in enumerate([u,m]):
                    Z=np.moveaxis((P@np.moveaxis(V,1,0).reshape(n,-1)).reshape(n,24,3),0,1)
                    for trans,F in enumerate([V,Z]):
                        h=np.linalg.norm(F,axis=-1)<=.30
                        if not trans: assert np.array_equal(h.sum(0),h0.sum(0))
                        for row in report(h,x,L):
                            rows.append(dict(g=g,id=k,source=src,shuffle=shuffle,cage=trans,
                                  rms=np.sqrt(np.mean(F**2)),**row))
            print(g,k,flush=True)
    a=pd.DataFrame(rows)
    a.to_csv(dest/'cage_detail.csv',index=False)
    pd.DataFrame(acts).to_csv(dest/'cage_geometry.csv',index=False)
    keys=['g','source','shuffle','cage','d']
    out=a.groupby(keys).mean(numeric_only=True).reset_index()
    assert (a.groupby(keys).size()==16).all() and len(out)==80
    out=out.drop(columns=['id'])
    out['ratio']=out.D/out.S
    out.to_csv(dest/'cage.csv',index=False)
    print(out[out.d==4].to_string(index=False))
if __name__=='__main__':main()

