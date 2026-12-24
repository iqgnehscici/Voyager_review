"""Frozen, periodic, initial-structure graph for conditional displacement models."""
from pathlib import Path
import ctypes as ct,hashlib
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import eval_legendre
from hard import mic,seed,darr
from prepare import atomic
from functools import lru_cache

@lru_cache(1)
def mc_library():
    a=ct.CDLL(str(Path('env/cages.dll').resolve()))
    a.cages.argtypes=[ct.c_int,ct.c_double,darr,darr,ct.c_uint64,ct.c_int,ct.c_int,ct.c_double,darr,darr,darr]
    a.cages.restype=ct.c_int
    return a
def cage_features(x,z,L,sweeps=1500):
    """A short, seeded approximation to a confined configurational average.
    This is evaluated once per structure and held fixed for every stochastic draw."""
    m=np.zeros_like(x,dtype=float,order='C')
    var=np.zeros(len(x));accept=np.zeros(len(x))
    rs=.5-.075*z
    code=mc_library().cages(len(x),L,np.ascontiguousarray(x,float),rs,seed('cage-features',2026),sweeps//3,sweeps,.052,m,var,accept)
    assert code==0 and np.min(var)>0 and np.all(np.linalg.norm(m,axis=1)<=rs+1.e-8)
    return m,var,accept
def directions(x,L,n):
    a=np.minimum(x%L,np.nextafter(L,0))
    dd,ind=cKDTree(a,boxsize=L).query(a,k=n+1)
    assert np.all(ind[:,0]==np.arange(len(x)))
    ind=ind[:,1:];dd=dd[:,1:]
    dh=mic(a[ind]-a[:,None],L)/dd[:,:,None]
    return ind,dd,dh
def frame(dh):
    """Orthonormal local axes from the closest two noncollinear initial bonds."""
    d=dh.shape[-1];a=dh[:,0];orth=dh-(dh*a[:,None]).sum(-1)[:,:,None]*a[:,None]
    mask=np.linalg.norm(orth,axis=-1)>.1
    assert np.all(mask.any(axis=1))
    b=orth[np.arange(len(a)),mask.argmax(1)];b=b/np.linalg.norm(b,axis=-1)[:,None]
    parts=[a,b]+([np.cross(a,b)] if d==3 else [])
    R=np.stack(parts,axis=2)
    assert np.max(abs(R.transpose(0,2,1)@R-np.eye(d)))<1.e-8
    return R
def orientations(dh,nn):
    d=dh.shape[-1];u=dh[:,:nn]
    if d==3:
        q=u@u.transpose(0,2,1)
        return np.stack([np.sqrt(np.maximum(0,eval_legendre(h,q).mean((1,2)))) for h in [2,3,4,5,6,7,8,10,12]],axis=1)
    angles=np.arctan2(u[:,:,1],u[:,:,0])
    return np.stack([abs(np.exp(1j*h*angles).mean(1))for h in range(2,11)],axis=1)
def radial(d,lo,hi,steps,width):
    return np.exp(-.5*((d[...,None]-np.linspace(lo,hi,steps))/width)**2)
def features(x,z,L,aux=True):
    x=np.asarray(x,float);z=np.asarray(z,dtype=int)
    _,t=np.unique(z,return_inverse=True)
    n,d=x.shape
    z0=np.eye(t.max()+1)[t]
    ind,r,u=directions(x,L,24)
    R=frame(u)
    ur=u@R
    if d==3:contact=1.-.075*(t[:,None]+t[ind])
    else:contact=np.ones_like(r)
    dr=r-contact
    nn=12 if d==3 else 6
    edge=[z0[ind],radial(r,.72,2.05,14,.10),radial(dr,-.04,.70,12,.067),
          np.stack([r,dr,np.exp(-np.maximum(0,dr)*18),np.exp(-np.maximum(0,dr)*6)],axis=2)]
    node=[z0,orientations(u,nn),np.sort(dr,axis=1)[:,:nn+2],np.linalg.norm(u[:,:nn].mean(1),axis=1,keepdims=True)]
    # Only hard spheres have a physically defined impenetrability constraint.
    shift=np.zeros_like(x)
    if aux and d==3:
        if aux=='extended':
            from precision import extended
            shift,var,accept=extended(x,t,L)
        else:
            shift,var,accept=cage_features(x,t,L)
        sh=mic(x[ind]+shift[ind]-(x+shift)[:,None],L)
        s=np.linalg.norm(sh,axis=2)
        shunit=sh/s[:,:,None]
        node.extend([orientations(shunit,nn),np.sort(s-contact,axis=1)[:,:nn+2],
                  np.stack([np.linalg.norm(shift,axis=1),np.log(var),accept],axis=1)])
        edge.extend([radial(s-contact,-.04,.7,12,.067),np.stack([s,s-contact,(shift[:,None]*u).sum(-1),(shift[ind]*u).sum(-1)],axis=2)])
    # Species-resolved radial coordination. Angles are contracted to invariants.
    e=np.concatenate(edge,axis=-1)
    for a in range(z0.shape[1]):
        node.append((e[:,:,z0.shape[1]:]*z0[ind,a:a+1]).sum(axis=1))
    node=np.concatenate(node,axis=-1)
    # GNN starts with both first-shell and averaged second-shell information.
    w=np.exp(-3*np.maximum(0,dr));w/=w.sum(1,keepdims=True)
    smooth=np.einsum('ij,ijk->ik',w,node[ind])
    node=np.concatenate([node,smooth],axis=-1)
    assert np.isfinite(node).all() and np.isfinite(e).all()
    return dict(node=node.astype('f'),edge=e.astype('f'),adj=ind.astype('i'),dir=ur.astype('f'),
        frame=R.astype('f'),shift=np.einsum('ni,nij->nj',shift,R).astype('f'),types=t.astype('i'))
def cached(x,z,L,aux=True):
    root=Path('data/features')
    root.mkdir(exist_ok=True)
    key=hashlib.sha256()
    key.update(str(aux).encode());key.update(Path(__file__).read_bytes())
    for a in [x,z,L]:key.update(np.ascontiguousarray(a).tobytes())
    path=root/(key.hexdigest()+'.npz')
    if path.exists():
        with np.load(path) as f:return {k:f[k]for k in f.files}
    obj=features(x,z,L,aux)
    atomic(path,**obj)
    return obj
if __name__=='__main__':
    from release import setup
    import time
    _,x,z,L=setup(.55,'dev',0)
    start=time.time();f=cached(x,z,L)
    print('shape',[(q,v.shape) for q,v in f.items()],'seconds',time.time()-start)
    print('mean shift',np.linalg.norm(f['shift'],axis=-1).mean())
