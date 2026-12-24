"""C6: confidence curves. Source records are shared with protocols 06–08 and 13."""
from pathlib import Path
import math,sys,json
import numpy as np
from colors import C,cyclic,signals,codes,T,table,ka,cases,g4ids,g4raw
from clock_statistics import cells,grid,clockmatch,DSET,LAM,logmean
out=Path('results/depth');out.mkdir(exist_ok=True)
def pairdata(x,L,Z,g,k):
    M,N=Z.shape
    P=clockmatch(M,T,k,2)
    i=P[...,0];j=P[...,1]
    h=(Z==np.arange(N))
    S=(h[i]!=h[j]).sum(-1)/N
    G=codes([0],g,3,k,M,N)
    full=[];color=[]
    for d in DSET:
        b=grid(x,L,d)
        A=cyclic(Z,G,b,3)
        H,Y,J=signals(A)
        L1=(H[0]-Y[0]-J[0]**2).sum(-1)
        ell=(L1[i]+L1[j])/N
        assert ell.max()<=3. and S.max()<=1
        def D(y):
            delta=y[i]-y[j]
            return np.minimum((np.maximum(delta,0)**2).sum(-1),(np.minimum(delta,0)**2).sum(-1))/N
        full.append([D(cells(h.astype(float),b)),S])
        color.append([D(Y[0]),ell])
    return full,color
def curve(data,kind,m):
    # [starts, d, 2 channels, matchings, pairs]
    D=data[:,:,0];sub=data[:,:,1]
    stat=(D/m-sub) if kind=='full' else ((D-sub-m*.5)/(3.+m*.5))
    assert stat.min()>=-1.-1.e-12
    with np.errstate(divide="ignore"):
        v=np.log(np.maximum(0,1+stat[...,None]*LAM)).sum(-2)
    by=logmean(v,2)
    return logmean(by.sum(0))/np.log(10)
def bound(data,kind,target):
    l,h=1.,4096.
    ref=np.log10(target)
    if curve(data,kind,l)<ref:return 1.
    assert curve(data,kind,h)<ref
    for _ in range(35):
        mid=(h+l)*.5
        if curve(data,kind,mid)>=ref:l=mid
        else:h=mid
    return l
def calculate(g):
    ids=cases(T,2) if g==2 else g4ids
    allrows=[]
    for k in ids:
        if g==2:
            x,L,_,H,_,_=ka(2,T,k)
            Z=H[-1]
        else:
            _,x,L,_,zs=g4raw(k)
            Z=zs['raw']
        allrows.append(pairdata(x,L,Z,g,k))
    data=np.asarray(allrows)
    np.savez_compressed(out/f'G{g}_stat.npz',obs=data,ids=ids)
    rows=[];vals=[]
    for j,kind in enumerate(['full','paint']):
        d=data[:,j]
        stops=[1,2,3,4,6,8,12,16,24,32,64,128,256,512,1024,2048,4096]
        r=[curve(d,kind,m) for m in stops]
        assert np.max(np.diff(r))<=1.e-10
        vals.extend([dict(g=g,kind=kind,m=m,logE=v) for m,v in zip(stops,r)])
        for ref in [80,380]:rows.append(dict(g=g,kind=kind,target=ref,lower=bound(d,kind,ref)))
    table(out/f'G{g}_curve.csv',vals);table(out/f'G{g}_limits.csv',rows)
def demo():
    N=48
    rng=np.random.default_rng(412)
    x=np.repeat(np.array([[2.,2.,2.],[12.,12.,12.]]),24,axis=0)
    x+=rng.uniform(-.01,.01,size=x.shape)
    Z=np.tile(np.arange(N),(24,1));Z[::2]=np.arange(N)^1
    for case in ('homogeneous','opposed'):
        if case=='opposed':Z[:,:24]=Z[::-1,:24].copy()
        d=np.array([pairdata(x,16.,Z,2,j+1) for j in range(16)])
        for j,kind in enumerate(['full','paint']):
            seq=[curve(d[:,j],kind,m) for m in [1,2,4,8,16,32,48]]
            assert np.max(np.diff(seq))<1.e-10
            if j==0:
                if case=='homogeneous':assert bound(d[:,j],kind,80)==1.
                else:assert 1<bound(d[:,j],kind,80)<24.
            print(case,kind,seq[0],bound(d[:,j],kind,80))
if __name__=='__main__':
    if sys.argv[1]=='test':demo()
    else:calculate(int(sys.argv[1]))

