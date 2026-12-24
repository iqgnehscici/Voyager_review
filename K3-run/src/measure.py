"""Fast K3 estimators independently checked against the small-system reference."""
import numpy as np, ctypes as ct,sys,hashlib
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from functools import lru_cache
import k3_tools as k
from hard import rng,seed
@lru_cache(1)
def orders():
    lib=ct.CDLL(str(Path('env/order.dll').resolve()))
    arr=lambda dtype:np.ctypeslib.ndpointer(dtype=dtype,flags='C_CONTIGUOUS')
    ii,ll,ff=arr(np.int32),arr(np.int64),arr(float)
    lib.wc.argtypes=[ct.c_int,ct.c_int,ct.c_int,ii,ii,ct.c_int,ii,ii,ll,ll,ff,ct.c_int]
    lib.wc.restype=ct.c_int
    return lib
def score(s,z,c,disjoint=False,wantq=True,details=False,geo=None):
    s=np.asarray(s);z=np.asarray(z);c=np.asarray(c)
    L,N=s.shape
    assert L>=2 and z.shape==c.shape==(N,) and np.isfinite(s).all()
    if disjoint:
        assert L%2==0
        i=np.arange(0,L,2,dtype='i');j=i+1
    else:
        i,j=(x.astype('i') for x in np.triu_indices(L,1))
    if geo is None:geo=k.geometry(z,c)
    bins,b=np.unique(c,return_inverse=True);B=len(bins)
    maps,elems={},{}
    D=np.zeros(len(i));Q=np.zeros(len(i))
    for t,a in geo['lam'].items():
        take=z==t
        label=np.ascontiguousarray(b[take],np.int32);n=len(label)
        o=np.ascontiguousarray(np.argsort(s[:,take],axis=1,kind='stable'),np.int32)
        Y=np.zeros((L,B))
        K=np.zeros(len(i),np.int64);AB=np.zeros_like(K)
        code=orders().wc(n,L,B,label,o,len(i),i,j,K,AB,Y,int(wantq))
        if code:raise ValueError(('order status',code))
        assert K.min()>=0 and (not wantq or (AB-2*K).min()>=0)
        D+=a*K/n
        if wantq:Q+=(AB-2*K)/(n*n)
        maps[t]=Y/n
        if details:elems[t]=(K,AB)
    y=sum(maps.values())
    W=np.square(y[i]-y[j]).sum(axis=1)
    assert np.max(D)<=geo['B_D']+1.e-7
    out=dict(W=W,D=D,maps=maps,**geo)
    if wantq:out.update(Q=Q,R=W-Q)
    if details:out['integer']=elems
    return out

def average_graph(x,L,cutoff=None,nn=None):
    x=np.minimum(np.mod(x,L),np.nextafter(L,0));N=len(x)
    tree=cKDTree(x,boxsize=L)
    if cutoff is not None:
        a,b=tree.query_pairs(cutoff,output_type='ndarray').T
        i,j=np.r_[a,b],np.r_[b,a]
    else:
        d,b=tree.query(x,k=nn+1)
        assert np.all(b[:,0]==np.arange(N)) and d[:,1].min()>0
        i,j=np.repeat(np.arange(N),nn),b[:,1:].ravel()
    deg=np.bincount(i,minlength=N)
    assert deg.min()>0
    return csr_matrix((1./deg[i],(i,j)),shape=(N,N))
def relative(u,G):
    l,n,d=u.shape
    means=G@u.transpose(1,0,2).reshape(n,l*d)
    return u-means.reshape(n,l,d).transpose(1,0,2)
def private(u,*keys):
    l,n,d=u.shape
    order=rng(*keys).permuted(np.broadcast_to(np.arange(l)[:,None],(l,n)),axis=0)
    return u[order,np.arange(n)]
def separate(u,z,*keys):
    v=u.copy();take=z!=z.min()
    v[:,take]=v[rng(*keys).permutation(len(u))][:,take]
    return v
def pair_stats(maps):
    A,*rest=maps.values()
    B=sum(rest)
    C=A-A.mean(0);D=B-B.mean(0)
    S=C@D.T
    mult=S==S.max(1,keepdims=True)
    tied=mult.sum(1)
    hits=mult/tied[:,None]
    return float(np.trace(hits)/len(S)),float(4*np.trace(S)/(len(S)-1)),hits,int(sum(tied>1))
def summarize(s,ell=0):
    out={q:float(s[q].mean()) for q in ('W','Q','D','R') if q in s}
    out.update({q:float(s[q]) for q in ('a1','B_D','M','L1','rho')})
    out['Xi']=out['W']/out['D'] if out['D'] else None
    if 'Q' in out:out['F']=1-out['Q']/out['W'] if out['W'] else None
    if len(s['maps'])>1:
        maps=s['maps'] if ell==0 else {q:a[:ell] for q,a in s['maps'].items()}
        out['retrieval'],out['loss'],h,out['ties']=pair_stats(maps)
        out['frac']=out['loss']/out['W'] if out['W'] else None
        return out,h
    return out,None
def scorevec(u,z,c,G=None,wantq=True,disjoint=False,details=False,geo=None):
    if G is not None:u=relative(u,G)
    return score(np.square(u).sum(axis=-1),z,c,disjoint=disjoint,wantq=wantq,details=details,geo=geo)
def grouped(x,u,L,c,seed=12,disjoint=False,details=False):
    packs=k.groups(x,L,c,2*x.shape[1]+4,seed)
    gc=c[packs[:,0]]
    assert np.all(c[packs]==gc[:,None])
    y=k.filtered_scores(x,u,L,packs)
    s=score(y,np.zeros(len(gc),np.int32),gc,disjoint=disjoint,details=details)
    s['ngroups']=len(gc)
    return s,packs,y
def permute_p(hits,repeats=9999,key=0):
    r=rng('panel-permutation',key)
    obs=sum(np.trace(h) for h in hits)
    null=np.zeros(repeats)
    for h in hits:
        l=len(h)
        perm=r.permuted(np.broadcast_to(np.arange(l),(repeats,l)),axis=1)
        null+=h[np.arange(l),perm].sum(1)
    return float((1+sum(null>=obs-1e-9))/(repeats+1))
def tests():
    r=rng('check')
    for n in [10,16,62,110,680,1300,2000]:
        b=r.integers(0,7,n);z=r.integers(0,2,n)
        v=r.integers(-20,20,(6,n))
        a=score(v,z,b,details=True)
        q=k.score(v,z,b)
        for key in ['W','Q','D','R']:
            np.testing.assert_allclose(a[key],q[key],atol=2.e-11,rtol=1e-11)
        ss=score(v,z,b,disjoint=True)
        for key in ['W','Q','D','R']:np.testing.assert_allclose(a[key][[0,9,14]],ss[key])
        print('score parity',n)
    x=r.random((1000,3))+.2
    u=r.normal(size=(10,len(x),3))
    G=average_graph(x,1.,nn=12)
    np.testing.assert_allclose(k.cage(x,u,1.,12),relative(u,G),atol=2.e-12)
    print('cage parity')
    import time
    with np.load('data/replay/results/reserved/T044.npz') as f, np.load('data/G8/T044_10008.npz') as g:
        x=g['x'];u=g['u'];z=g['types'];c=k.cells_at(x,g['box'][0],4)
        t=time.perf_counter();s=scorevec(u,z,c,details=True)
        print('G8 time',time.perf_counter()-t)
        for h,(K,AB) in s['integer'].items():
            np.testing.assert_array_equal(K,f['K'][0,h])
            np.testing.assert_array_equal(AB,(f['A'][0,h]+f['B'][0,h]))
        np.testing.assert_allclose(s['W'],f['W'][0].astype(float)/(819*3277)**2,rtol=1e-10)
        print(summarize(s)[0])
    print('PASS')
if __name__=='__main__':tests()
