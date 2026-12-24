"""Deterministic short-range dynamics with ordering of force evaluations independent of list rebuilds."""
from pathlib import Path
import numpy as np
import ctypes as ct
import hashlib
from itertools import permutations,combinations
from scipy.spatial import cKDTree
PERM=np.asarray([[0,1,2],[1,2,0],[2,0,1],[0,2,1],[1,0,2],[2,1,0]],int)
SGN=np.array([1,1,1,-1,-1,-1])
IDS=[u+25*j for u in (1,13) for j in range(16)]
SIG=np.array([1.,.8,.88])
EPS=np.array([1.,1.5,.5])
def lib():
    path=next(p for p in [Path('build/liblocal.dylib'),Path('build/liblocal.so')] if p.exists())
    dll=ct.CDLL(str(path.resolve()))
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    integer=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
    dll.simulate.argtypes=[ct.c_int,arr,arr,integer,ct.c_double,ct.c_double,ct.c_double,ct.c_int,integer,arr,arr,arr,ct.c_int]
    dll.simulate.restype=ct.c_int
    return dll
def start(idx):
    p=Path(f'data/starts/T050_{idx}.npz')
    with np.load(p,allow_pickle=False) as a:
        x=np.ascontiguousarray(a["x"],float); h=np.ascontiguousarray(a["types"],np.int32)
        L=float(a["box"][0])
        assert abs(float(a["T"])-.50)<1.e-9
    center=(x%L)-L/2
    q=np.where(h==0)[0]
    src=q[np.argsort(np.linalg.norm(center[q],axis=1),kind='stable')[:3]]
    sep=x[:,None]-x[src];sep-=L*np.rint(sep/L)
    r=np.linalg.norm(sep,axis=2)
    dist=r.min(axis=1)
    d1=(r<2.5*SIG[h,None]).any(1)&(dist>0)
    return x,h,L,src,dist,d1
def init(idx,draw):
    generator=np.random.default_rng([620474,50,idx,draw])
    v=generator.standard_normal((4096,3))
    v-=v.mean(0)
    v*=np.sqrt((v.size-3)*.50/(v*v).sum())
    return v
def velocities(idx,draw,v,src,arm):
    if arm=="tiny":
        # Six independent tangent directions in the zero-momentum 6D subspace.
        q=v[src]; u=q.mean(0)
        a=q-u; r=np.linalg.norm(a)
        rng=np.random.default_rng([620475,50,idx,draw])
        b=rng.standard_normal((6,3,3))
        b-=b.mean(1,keepdims=True)
        b-=(a*b).sum(axis=(1,2),keepdims=True)*a/(r*r)
        C=u+np.cos(1.e-6)*a+np.sin(1.e-6)*r*b/np.linalg.norm(b,axis=(1,2),keepdims=True)
    else:
        C=v[src][PERM]
    vals=np.repeat(v[None],6,axis=0)
    vals[:,src]=C
    assert np.max(abs(C.sum(1)-v[src].sum(0)))<1.e-12
    assert np.max(abs((C*C).sum((1,2))-(v[src]**2).sum()))<1.e-11
    return vals
def integrate(dll,x,h,L,v,dt,nstep,smooth,skin=.30):
    n=len(x)
    ns=np.ascontiguousarray(nstep,dtype=np.int32)
    X=np.empty((len(ns),n,3));stats=np.empty((len(ns),6));f=np.empty_like(x)
    rc=dll.simulate(n,x,v,h,L,dt,skin,len(ns),ns,X,stats,f,int(smooth))
    if rc or not np.isfinite(X).all() or not np.isfinite(stats).all():
        raise RuntimeError('Bad integration, status %s'%rc)
    if stats[:,3].max()>=.002 or stats[:,4].max()>=1.e-6:
        raise RuntimeError('Energy or momentum check failed')
    return X-x,stats,f
def bins(x,L,d):
    return np.ravel_multi_index(np.floor((x%L)*d/L).astype(int).T,(d,)*3)
def checksum(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
