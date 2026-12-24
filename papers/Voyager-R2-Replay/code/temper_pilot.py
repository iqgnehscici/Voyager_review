"""Pilot resampling from the already opened G2 endpoints. Does not read new temperature records."""
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
import json
from glass_md import path,start
from glass_inputs import cases
K=4096
def read(T):
    r=[]
    for i in cases(T,2):
        x,_,L,_=start(T,i)
        q=np.ravel_multi_index(np.floor((x%L)*4/L).astype(int).T,(4,4,4))
        p=[]
        for b in range(24):
            with np.load(path((T,i,b,1)),allow_pickle=False) as z:
                d=z["X"][-1]-x;d-=L*np.rint(d/L)
                p.append((d*d).sum(1)<=.30**2)
        h=np.array(p)
        y=np.array([np.bincount(q[a],minlength=64) for a in h])
        j,k=np.triu_indices(24,1)
        S=(h[j]!=h[k]).sum(1);dy=y[j]-y[k]
        D=np.minimum((np.maximum(dy,0)**2).sum(1),(np.minimum(dy,0)**2).sum(1))
        r.append(np.stack([D/K,S/K,(h[j].mean(1)+h[k].mean(1))/2,(D>S)*1.],axis=-1))
    return np.array(r)
def score(b):
    return (logsumexp(np.log1p(b[...,None]*np.array([.25,.5,.75,.95])).sum((1,2)),axis=-1)-np.log(4))/np.log(10)
def res(z):
    return dict(p05p50p95=np.percentile(z,[5,50,95]).tolist(),at80=float((z>=np.log10(80)).mean()),at800=float((z>=np.log10(800)).mean()))
def go():
    rng=np.random.default_rng(620477)
    out={}
    test=[];q=[];prob=[]
    for T in ('04685','056'):
        a=read(T)
        b=a[rng.integers(len(a), size=(2000,16,1)),rng.integers(276,size=(2000,16,12))]
        d,s,y,p=b.transpose(3,0,1,2)
        u=np.minimum(d,1)
        test.append(score((u*.75-s) if T=='04685' else (1.1*s-u)))
        q.append(y);prob.append(p)
        out[T]=dict(unclipped=a[:,:,0].mean()/a[:,:,1].mean(),clipped=np.minimum(a[:,:,0],1).mean()/a[:,:,1].mean(),
           meanQ=a[:,:,2].mean(),event=a[:,:,3].mean(),power=res(test[-1]))
    diff=q[0]-q[1]
    out['Q']=res(np.minimum(score((.1-diff)/.9),score((.1+diff)/.9)))
    gap=prob[0]-prob[1]
    out['eventdiff']=res(score((gap-.15)/1.15))
    print(json.dumps(out,indent=1))
    Path('checks/temperature_pilot.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':go()
