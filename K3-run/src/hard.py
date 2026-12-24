"""EDMD adapter, reproducible input and tests for the fresh binary glass."""
import ctypes as ct, hashlib, sys, os, time,json,subprocess
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist
darr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
@lru_cache(None)
def kernel(libfile):
    lib=ct.CDLL(str(Path('env',libfile+'.dll').resolve()))
    lib.simulate.argtypes=[ct.c_int,ct.c_double,darr,darr,darr,ct.c_int,darr,darr,darr,darr,ct.c_uint64,ct.c_double,ct.c_int,ct.c_double]
    lib.simulate.restype=ct.c_int
    return lib
def seed(*keys):
    return int.from_bytes(hashlib.sha256(('|'.join(map(str,(231223,)+keys))).encode()).digest()[:8],'little') or 1
def rng(*keys):return np.random.default_rng(seed(*keys))
def velocities(n,*keys):
    v=rng(*keys).standard_normal((n,3))
    v-=v.mean(axis=0)
    return v*np.sqrt((3*n)/np.sum(v*v))
def read_sph(path):
    with open(path,'rb') as f:
        n=int(f.readline().split()[0])
        side=np.fromstring(f.readline().decode(),sep=' ')
        assert len(side)==3 and np.ptp(side)<1.e-10
        raw=np.loadtxt(f,usecols=(1,2,3,4))
    assert raw.shape==(n,4) and np.isfinite(raw).all()
    typ=np.where(raw[:,3]==.5,0,1)
    assert np.array_equal(raw[:,3],.5-.075*typ) and np.bincount(typ).tolist()==[3*n//10,7*n//10]
    return np.ascontiguousarray(raw[:,:3]),typ,float(side[0])
def mic(dx,L):return dx-L*np.rint(dx/L)
def overlap_check(x,z,L,tol=1.e-7):
    n=len(z)
    tree=cKDTree(np.minimum(np.mod(x,L),np.nextafter(L,0)),boxsize=L)
    i,j=tree.query_pairs(1.07,output_type='ndarray').T
    gap=np.linalg.norm(mic(x[i]-x[j],L),axis=1)-(1.-.075*(z[i]+z[j]))
    assert np.min(gap)>=-tol, (np.min(gap),i[np.argmin(gap)],j[np.argmin(gap)])
    return float(np.min(gap))
def simulate(x,z,L,v,times,thermo=0,skin=.31,mode=1,factor=48,lib='hs'):
    x=np.ascontiguousarray(x,float);v=np.ascontiguousarray(v,float)
    z=np.asarray(z,int)
    times=np.atleast_1d(np.ascontiguousarray(times,float))
    assert times.ndim==1 and np.all(np.diff(times)>0) and times[0]>=0 and times[-1]*len(z)*factor<2e9
    n=len(x)
    assert len(z)==n and x.shape==v.shape==(n,3) and set(np.unique(z))<={0,1}
    X=np.empty((len(times),n,3));V=np.empty_like(X);stats=np.empty((len(times),11))
    code=kernel(lib).simulate(n,L,.5-.075*z,x,v,len(times),times,X,V,stats,thermo,skin,mode,factor)
    if code: raise RuntimeError(('EDMD status',code))
    assert np.isfinite(stats).all() and np.isfinite(X).all() and np.isfinite(V).all()
    if not thermo:
        assert np.max(abs(stats[:,0]-(v*v).sum()/(3*n)))<1e-8 and np.max(abs(stats[:,1]-np.linalg.norm(v.mean(0))))<1e-8
    return X,V,stats
def grow(eta,num,root,purpose='dev'):
    root=Path(root);root.mkdir(exist_ok=True,parents=True)
    key=seed('HS',eta,purpose,num,'grow')%(2**32-1)+1
    target=root/'last.sph'
    if not target.exists():
        with (root/'growth.log').open('wb') as f:
            subprocess.run([str(Path('env/grow.exe').resolve()),str(key),str(eta)],cwd=root,stdout=f,stderr=f,check=True,timeout=240)
    x,z,L=read_sph(target)
    assert abs(np.pi/6*((1-.15*z)**3).sum()/L**3-eta)<1.e-10
    overlap_check(x,z,L)
    return x,z,L
def brute(x,z,L,v,tmax):
    """Independent short-time O(n^2) times from the current state, without a neighbor list."""
    x=x.copy();v=v.copy()
    i,j=np.triu_indices(len(x),1)
    t=0.;count=0
    while t<tmax:
        dx=mic(x[i]-x[j],L);dv=v[i]-v[j]
        a=np.sum(dv**2,1);b=np.sum(dx*dv,1);c=np.sum(dx**2,1)-(1-.075*(z[i]+z[j]))**2
        disc=b*b-a*c
        tcoll=np.where((disc>0)&(b<0),(-b-np.sqrt(np.maximum(0,disc)))/np.maximum(a,1e-100),np.inf)
        k=np.argmin(tcoll)
        if t+tcoll[k]>tmax:
            x+=v*(tmax-t);break
        t+=tcoll[k];x+=v*tcoll[k]
        r=mic(x[i[k]]-x[j[k]],L);impulse=(v[i[k]]-v[j[k]])@r/(r@r)*r
        v[i[k]]-=impulse;v[j[k]]+=impulse;count+=1
    return x,v,count
def validate():
    # Small periodic lattice and independent all-pair oracle, including a periodic face event.
    for key in range(6):
        x=np.mgrid[0:4,0:4,0:4].reshape(3,-1).T*1.12
        x=x+rng('brute',key).uniform(-.018,.018,x.shape)
        z=rng('types',key).integers(0,2,len(x));v=velocities(len(x),'brute',key)
        v*=.55;L=4.48
        xx,vv,c=brute(x,z,L,v,.18)
        for mode in [0,1]:
            X,V,S=simulate(x,z,L,v,[.18],skin=.27,mode=mode)
            err=max(np.max(abs(X[0]-xx)),np.max(abs(V[0]-vv)))
            assert err<1.e-8 and int(S[-1,2])==c,(err,S[-1],c)
        print('small periodic oracle',key,c,err)
    for file in ['data/hs-source/snap.sph','data/bench-grow/last.sph']:
        x,z,L=read_sph(file);x%=L
        # The public small-system file has ~7e-7 residual overlap from printed
        # coordinates. Dilate it solely for the kernel speed and reversal test.
        if 'hs-source' in file:
            print('public initial gap',overlap_check(x,z,L,1e-5),'benchmark dilation 1.000002')
            x*=1.000002;L*=1.000002
        print(file,'min gap',overlap_check(x,z,L))
        v=velocities(len(z),'test')
        for mode in [0,1]:
            a=time.perf_counter()
            X,V,S=simulate(x,z,L,v,[.001,.01,.10,1,5],skin=.31,mode=mode)
            elapsed=time.perf_counter()-a
            gap=overlap_check(X[-1],z,L)
            print('kernel',mode,'s per time',elapsed/5,'ns per collision',1e9*elapsed/S[-1,2],'min gap',gap,'stats',S[-1],flush=True)
            if mode==0:xs=X.copy();vs=V.copy()
            else:
                print('early differences',np.max(abs(X-xs),axis=(1,2)),np.max(abs(V-vs),axis=(1,2)))
                assert np.max(abs(X[:2]-xs[:2]))<1.e-8
        # Short reverse integration of a many-particle state
        X,V,S=simulate(x,z,L,v,[.02])
        back,vv,_=simulate(X[-1],z,L,-V[-1],[.02])
        assert np.max(abs(back[0]-x))<1e-8 and np.max(abs(vv[0]+v))<1e-8
        X,V,S=simulate(x,z,L,v,[.1,1,5],thermo=seed('nvt'))
        print('Thermostat check',S[:,0],overlap_check(X[-1],z,L))
    print('PASS',flush=True)
if __name__=='__main__':validate()
