"""Fixed-start statistics for protocols 06 and 07. Run from the R2 root."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.special import logsumexp
from pathlib import Path
import ctypes as C

LAM=np.array([.25,.5,.9,1.])
DSET=(2,4,8)
NZ=32
def logmean(a,axis=None):
    x=np.asarray(a)
    return logsumexp(x,axis=axis)-np.log(x.size if axis is None else x.shape[axis])

def sample(x,ty,H,sub):
    if sub==0:return x,H
    b=(ty==0)
    lut=np.full(len(ty)+1,-1,int)
    lut[np.where(b)[0]]=np.arange(b.sum())
    return x[b],lut[H[...,b]]

def mutual(Z):
    """One directed entry at each endpoint of a reciprocal pair, h for each home."""
    M,k=Z.shape
    a=np.arange(k)
    h=(Z==a)
    mu=(Z>=0)&~h&(Z[np.arange(M)[:,None],Z]==a)
    assert np.max(mu.astype(int)+h)<=1 and np.all(mu.sum(1)%2==0)
    return h.astype(float),mu.astype(float)

def grid(x,L,d):
    if d==-1:return np.arange(len(x))
    bins=np.clip(np.floor(x%L*d/L).astype(int),0,d-1)
    return np.unique(bins@np.array([d*d,d,1]),return_inverse=True)[1].ravel()

def cells(h,ids):
    return np.array([np.bincount(ids,weights=r) for r in h])
def within(Z,mu,ids):
    return (mu*(ids[Z]==ids[None,:])).sum(axis=1)
def norms(x):
    g=x@x.T
    return np.diag(g)[None,:]+np.diag(g)[:,None]-2*g
def both(a):
    return a[:,None]+a[None,:]
def edge_sums(x,L,h,Z,mu,far=2.):
    k=len(x)
    ct=cKDTree(np.minimum(x%L,np.nextafter(L,0.)),boxsize=L)
    pairs=ct.query_pairs(np.nextafter(float(far),0.),output_type='ndarray')
    i,j=pairs.T
    r=np.r_[i,j,np.arange(k)]
    s=np.r_[j,i,np.arange(k)]
    A=csr_matrix((np.ones(len(r)),(r,s)),shape=(k,k))
    R=h.sum(1)
    g=np.outer(R,R)-h@(A@h.T)
    dx=x[Z]-x
    mask=np.sum((dx-L*np.rint(dx/L))**2,axis=-1)>=far**2
    cf=(mu*mask).sum(1)
    H=(both(np.diag(g))-2*g-both(cf))/(2*k)
    return A,H,1.+A.nnz/(2*k)

def paired(h,mut):
    # mut counts directed hits within the selected cells in each replica
    return (norms(h)-both(mut))
def matchings(M,T,ID,subset):
    rng=np.random.default_rng([620427,int(T),ID,subset])
    return np.array([rng.permutation(M) for _ in range(NZ)]).reshape(NZ,M//2,2)
def clockmatch(M,T,ID,m):
    if m==M:return np.arange(M).reshape(1,1,M)
    rng=np.random.default_rng([620431,int(T),ID,m])
    return np.array([rng.permutation(M) for _ in range(NZ)]).reshape(NZ,M//m,m)
def pairlogs(H,P):
    assert H.min()>=-1.-1.e-12
    v=H[P[:,:,0],P[:,:,1]]
    with np.errstate(divide="ignore"):
        return logmean(np.log(np.maximum(0.,1+v[:,:,None]*LAM)).sum(1),0)
def infbet(h,mu,bins=8192):
    m,k=h.shape
    p=h.mean(1)[None,:]
    l=(np.arange(bins)/bins)[:,None]
    dist=np.maximum(np.maximum(l-p,p-(l+1/bins)),0)
    low=k*dist*dist+l*l-(h+mu).mean(1)[None,:]
    assert low.min()>=-1
    with np.errstate(divide="ignore"):
        return np.array([np.min(np.log1p(lam*low).sum(axis=1)) for lam in LAM])

def separated(A,rng):
    k=A.shape[0]; b=np.ones(k,bool); chosen=np.zeros(k,bool)
    for i in rng.permutation(k):
        if b[i]:
            chosen[i]=1
            b[A.indices[A.indptr[i]:A.indptr[i+1]]]=False
    assert A[chosen,:][:,chosen].nnz==np.sum(chosen)
    return chosen
def fixedbets(x,L,Z,h,mu,T,ID,sub,far=False):
    M,k=h.shape
    P=matchings(M,T,ID,sub)
    I=norms(h)
    values=[]
    for d in (1,2,4):
        ids=grid(x,L,d)
        H=(paired(cells(h,ids),within(Z,mu,ids))-I)/(2*k)
        values.append(pairlogs(H,P))
    values.append(infbet(h,mu))
    vals=dict(fixed=np.stack(values))
    if far:
        A,H,div=edge_sums(x,L,h,Z,mu)
        rng=np.random.default_rng([620428,int(T),ID,sub])
        pack=[];size=[]
        for _ in range(16):
            b=separated(A,rng)
            hp=h[:,b]
            cp=(mu*(b[Z]&b[None,:])).sum(1)
            stat=(paired(hp.sum(1,keepdims=True),cp)-norms(hp))/(2*b.sum())
            pack.append(pairlogs(stat,P))
            size.append(b.sum())
        vals.update(far=np.array([pairlogs(H/div,P),logmean(pack,0)]),packing=np.array(size),scale=np.array(div))
    return vals

def rankstat(h,Y,cm):
    """Last two axes are launch and cell/site. Returns rank-1 and rank-2 tails minus noise per site."""
    m,k=h.shape[-2:]
    W=Y-Y.mean(-2,keepdims=True)
    S=W@np.swapaxes(W,-1,-2)/(m-1)
    eig=np.linalg.eigvalsh(S)
    tails=np.stack([eig[...,:-r].sum(-1) for r in [1,2]],-1)
    budget=h.var(-2,ddof=1).sum(-1)+cm.mean(-1)
    return (tails-budget[...,None])/k
def rankbets(h,Y,cm,T,ID):
    M,k=h.shape
    # h variances per group follow from row sums and the within-group Gram matrix
    g=h@h.T
    R=h.sum(1)
    output=[]
    for m in (6,12,24):
        P=clockmatch(M,T,ID,m)
        W=Y[P]; W-=W.mean(axis=2,keepdims=True)
        S=W@np.swapaxes(W,-2,-1)/(m-1)
        eig=np.linalg.eigvalsh(S)
        tails=np.stack([eig[...,:-r].sum(-1) for r in [1,2]],-1)
        ss=g[P[...,None],P[...,None,:]].sum(axis=(-1,-2))
        budget=(R[P].sum(2)-ss/m)/(m-1)+cm[P].mean(2)
        t=(tails-budget[...,None])/k
        val=1+LAM*t[...,None]*(m-1)/m
        assert val.min()>-1.e-11
        with np.errstate(divide='ignore'):
            output.append(logmean(np.log(np.maximum(val,0.)).sum(1),0))
    return np.stack(output,axis=1) # r,m,lambda

def clockstats(x,L,Z,h,mu,T,ID,tests=False):
    M,k=h.shape
    I=norms(h)
    B=I+both(mu.sum(1))
    P=clockmatch(M,T,ID,2) if tests else None
    ii=np.triu_indices(M,1)
    rows=[];bs=[];rs=[]
    for d in (-1,8,4,2,1):
        ids=grid(x,L,d)
        sizes=np.bincount(ids)
        Y=cells(h,ids)
        if d==-1:
            rd=h.sum(1)
            D=Dw=(I-abs(rd[:,None]-rd[None,:]))/2
            Bw=B
        else:
            delta=Y[:,None,:]-Y[None,:,:]
            pos=np.maximum(delta,0)**2
            neg=np.minimum(delta,0)**2
            D=np.minimum(pos.sum(2),neg.sum(2))
            Dw=np.minimum((pos/sizes).sum(2),(neg/sizes).sum(2))
            q=1./sizes[ids]
            Bw=both((h+mu)@q)-2*(h*q[None,:])@h.T
        if d==-1 or d==1:assert np.max(Dw-Bw)<1.e-9
        else:assert np.min(Dwp-Dw)>-1.e-8 and np.min(Bwp-Bw)>-1.e-8
        Dwp= Dw;Bwp=Bw
        cm=within(Z,mu,ids)
        rank=rankstat(h,Y,cm)
        if tests and d in DSET:
            rs.append(rankbets(h,Y,cm,T,ID))
            bs.append(pairlogs((D-B)/(2*k),P))
        rows.append(dict(d=d,ncell=len(sizes),nbar=k/len(sizes),
            D=D[ii].mean(),noise=B[ii].mean(),gap=(D-B)[ii].mean()/(2*k),
            Dw=Dw[ii].mean(),Bw=Bw[ii].mean(),gapw=(Dw-Bw)[ii].mean(),
            rk1=rank[0],rk2=rank[1],chiCell=Y.var(axis=0,ddof=1).sum()/k,
            BCell=cm.mean()/k))
    return rows, (dict(order=np.stack(bs[::-1]),rank=np.stack(rs[::-1],axis=1)) if tests else {})

def shells(x,L,h):
    N,M,k=h.shape
    z=np.ascontiguousarray((h.astype(np.uint32)*(np.uint32(1)<<np.arange(M,dtype=np.uint32))[None,:,None]).sum(1,dtype=np.uint32).T)
    out=np.zeros((6,N),dtype=np.int64)
    a=np.ascontiguousarray(x,np.float64);cnt=np.zeros(6,dtype=np.int64)
    file='build/libshells.dylib' if Path('build/libshells.dylib').is_file() else 'build/libshells.so'
    fn=C.CDLL(file).sum_shells
    fn.argtypes=[C.c_int,C.c_int,C.c_int,C.c_void_p,C.c_double,C.c_void_p,C.c_void_p,C.c_void_p]
    rc=fn(k,M,N,a.ctypes.data,L,z.ctypes.data,cnt.ctypes.data,out.ctypes.data)
    assert rc==0 and cnt.sum()==k*(k-1)//2
    return 2*cnt,out.T*2/(M*(M-1)*k)
def reciprocal(x,L,Z):
    """Unbiased sum of reciprocal covariances and directed return budget by shell."""
    M,k=Z.shape
    src=np.arange(k,dtype=np.int64)
    mask=(Z>=0)&(Z!=src)
    countkeys=(src*k+Z)[mask]
    key,a=np.unique(countkeys,return_counts=True)
    if not len(a):return np.zeros(6),np.zeros(6)
    j,i=key//k,key%k
    rev=i*k+j
    idx=np.searchsorted(key,rev)
    idx=np.minimum(len(key)-1,idx)
    b=a[idx]*(key[idx]==rev)
    disp=x[i]-x[j];disp-=L*np.rint(disp/L)
    shells=np.searchsorted([1,4,16,36,(L*.5)**2],np.sum(disp**2,axis=1),side='right')
    mu=mutual(Z)[1]
    n=np.bincount(np.searchsorted(key,countkeys),weights=mu[mask],minlength=len(key))
    raw=np.bincount(shells,weights=n,minlength=6)/(M*k)
    cov=np.bincount(shells,weights=M*n-a*b,minlength=6)/(M*(M-1)*k)
    return raw,cov
def moments(h,mu):
    k=h.shape[1]
    R=h.sum(1);Q=R.mean()/k
    chi=R.var(ddof=1)/k
    I=h.var(axis=0,ddof=1).sum()/k
    B=mu.sum(1).mean()/k
    assert I+B<=1+1.e-12
    return dict(k=k,Q=Q,chi=chi,I=I,B=B,G=chi-I-B,ceiling=1-Q**2)

def moments_all(x,L,H):
    hm=[mutual(Z) for Z in H]
    cnt,C=shells(x,L,np.array([z[0] for z in hm]))
    k=len(x)
    rows=[];splits=[]
    for t,((h,mu),Z) in enumerate(zip(hm,H)):
        base=moments(h,mu)
        b,c=reciprocal(x,L,Z)
        assert abs(b.sum()-base['B'])<1.e-10
        assert abs(C[t].sum()-base['chi']+base['I'])<1.e-9
        for j in range(6):
            splits.append(dict(lag=t,shell=j,ordered=cnt[j],cov=C[t,j],raw=b[j],rec=c[j],excess=C[t,j]-b[j]))
        for j,r in enumerate([2,4,6],2):
            base['C'+str(r)]=C[t,j:].sum()
            base['B'+str(r)]=b[j:].sum()
            base['G'+str(r)]=(C[t,j:]-b[j:]).sum()
        if cnt[2]>0 and cnt[4]>0:
            base['contrast']=k*(C[t,2]/cnt[2]-C[t,4]/cnt[4])
        base.update(lag=t,rec=c.sum(),sharp=C[t].sum()-c.sum())
        rows.append(base)
    return rows,splits,hm

