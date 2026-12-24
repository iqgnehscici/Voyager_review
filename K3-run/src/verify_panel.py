"""Replay one full structure from unwrapped vectors, using only NumPy and the standard library.

No simulator, compiled order routine, trained weights, SciPy, or original analysis code is used.
The independent algorithms are brute-force distances, SVD, star Laplacian eigenvalues,
packed comparison bits and per-cell endpoint differences. Use assertions (no -O).
"""
from pathlib import Path
import hashlib,json,math,sys
import numpy as np

def same(a,b):
    np.testing.assert_allclose(a,b,atol=2e-10,rtol=1e-11)

def partition(x,side,L):
    q=np.floor((x%L)/L*side).astype(int)
    return q[:,2]+side*(q[:,1]+side*q[:,0])

def distances(x,L):
    d=np.zeros((len(x),len(x)))
    for v in x.T:
        delta=np.abs(v[:,None]-v[None,:])
        d+=np.minimum(delta,L-delta)**2
    return d

def pack(x,L,c,dsq):
    rnd=np.random.default_rng(12)
    groups=[]
    for value in sorted(set(c)):
        row=list(rnd.permutation(np.where(c==value)[0]))
        while len(row)>=10:
            chosen=sorted(row,key=lambda p:dsq[row[0],p])[:10]
            groups.append(chosen)
            row=[p for p in row if p not in chosen]
    groups=np.array(groups)
    assert np.unique(groups).size==groups.size
    assert (c[groups]==c[groups[:,0],None]).all()
    return groups

def residual(x,L,groups,u):
    ang=(2*math.pi/L)*x[groups]
    basis=np.concatenate((np.ones((*groups.shape,1)),np.cos(ang),np.sin(ang)),axis=-1)
    left,s,_=np.linalg.svd(basis,full_matrices=True)
    assert np.max(s[:,0]/s[:,-1])<1.e8
    complement=left[:,:,7:].transpose(0,2,1)
    return np.sum((complement@u[:,groups])**2,axis=(-2,-1))/9.

def star(m):
    n=m.sum()
    # Direct cell-space star Laplacian for every possible occupied center.
    scores=[]
    for b in np.flatnonzero(m):
        incidence=-np.eye(len(m))
        incidence[b,:]+=1
        lap=(incidence*(m/n))@incidence.T
        scores.append(np.linalg.eigvalsh(lap)[-1])
    root=1e6*max(scores)
    if abs(root-round(root))<1e-7:
        # Check a potential exact grid tie using the secular equation.
        from fractions import Fraction
        q=int(round(root));a=m[m>0].tolist()
        a.remove(min(a))
        s=sum(Fraction(v*1000000,q*int(n)-v*1000000) for v in a)
        return (q+int(s>1))/1e6
    return math.ceil(root)/1e6

def compute(values,z,c,qterm=True):
    x,v=np.unique(c,return_inverse=True)
    h=len(x)
    a,b=np.triu_indices(len(values),1)
    q=np.zeros(len(a));d=np.zeros(len(a))
    cap=np.zeros(h);occ=np.zeros(h);den=0.
    maps=[]
    lookup=np.fromiter((j.bit_count()for j in range(256)),dtype=np.uint8)
    for t in np.unique(z):
        subset=np.flatnonzero(z==t)
        n=len(subset);cell=v[subset]
        m=np.bincount(cell,minlength=h)
        lam=star(m)
        cap=np.maximum(cap,(m/n)/lam)
        occ+=m/lam
        den+=lam*(n*n-int(m@m))/(2*n)
        # Generate the raw order comparison tensor by direct ordered comparisons.
        score=values[:,subset]
        less=score[:,:,None]<score[:,None,:]
        less|=(score[:,:,None]==score[:,None,:])&np.triu(np.ones((n,n),bool),1)
        rank=less.sum(1)
        y=np.zeros((len(rank),h))
        for i,row in enumerate(rank):np.add.at(y[i],cell,2*row+1)
        maps.append(y/(2*n))
        other=cell[:,None]!=cell[None,:]
        unique=np.triu(other,1)
        # One bit per unordered comparison, grouped only for fast counting.
        packed=np.packbits(less[:,unique],axis=1)
        count=np.array([int(lookup[u^w].sum())for u,w in zip(packed[a],packed[b])],dtype=np.int64)
        d+=lam*count/n
        if qterm:
            # For each endpoint accumulate directed wins against sites in each *other* cell.
            wins=(less&other).transpose(0,2,1)
            order=np.argsort(cell)
            starts=np.cumsum(np.r_[0,m[:-1]])
            # The fresh panels have both species in every occupied cell.
            assert np.all(m>0)
            bycell=np.add.reduceat(wins[:,:,order],starts,axis=2,dtype=np.int16)
            for j,(r,s) in enumerate(zip(a,b)):
                delta=(bycell[r]-bycell[s]).astype(np.int64)
                q[j]+=((delta.sum(1)**2).sum()+(delta**2).sum()-2*count[j])/(n*n)
    y=sum(maps)
    w=((y[a]-y[b])**2).sum(1)
    record=dict(W=w,D=d,a1=min(h,cap.sum()+h*cap.max(),occ.max()),L1=cap.sum(),rho=cap.max(),M=occ.max(),B_D=math.ceil(den))
    if qterm:record['Q']=q
    if len(maps)==2:
        left,right=[v-v.mean(0)for v in maps]
        prod=left@right.T
        hits=prod==np.max(prod,axis=1)[:,None]
        probs=hits/hits.sum(1)[:,None]
        record.update(retrieval=np.trace(probs)/len(probs),loss=4*np.trace(prod)/(len(prod)-1),hits=probs)
    return record

def verify(path,idx=None):
    name=Path(path)/('structure-zero.npz' if idx is None else f'all/structure-{idx:03}.npz')
    s=json.loads(name.with_suffix('.json').read_text())
    assert s['sha256']==hashlib.sha256(name.read_bytes()).hexdigest()
    with np.load(name,allow_pickle=False)as f:
        x=f['x'];z=f['z'];L=float(f['L']);u=f['u']
        assert np.all((x>=0)&(x<L)) and nshape(x,u) and int(f['id'])==s['start']==(0 if idx is None else idx)
        print(Path(path).name,'structure',s['start'],'at t',float(f['t']))
        def check(view,val,z,c):
            r=compute(val,z,c,view!='transfer')
            for key,a in r.items():
                field=view+'_'+key
                if field not in f:
                    assert key=='hits' and view=='transfer'
                else:same(a,f[field])
            print(view,'pairs',len(r['W']),'mean W, D, ratio',*[round(float(v),6)for v in
                (r['W'].mean(),r['D'].mean(),r['W'].sum()/r['D'].sum())])
        c=partition(x,3,L)
        raw=np.linalg.norm(u,axis=-1)**2
        check('raw',raw,z,c)
        d=distances(x,L)
        nn=np.argpartition(d,kth=12,axis=1)[:,:13]
        # Subtract the 12 neighbors, excluding the center.
        vel=u-(u[:,nn].sum(2)-u)/12
        check('cage',np.linalg.norm(vel,axis=-1)**2,z,c)
        g=pack(x,L,c,d)
        check('group',residual(x,L,g,u),np.zeros(len(g),int),c[g[:,0]])
        if 'transfer_W'in f:check('transfer',raw,z,partition(x,4,L))
        print('All recorded comparisons on the selected structure reproduced.')
def nshape(x,u):
    return x.shape==(2000,3) and u.shape==(24,2000,3) and np.isfinite(u).all()
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O.')
    assert len(sys.argv)>1
    for arg in sys.argv[1:]:
        if arg=='--all':continue
        if '--all' not in sys.argv[1:]:
            verify(arg)
            continue
        meta=json.loads((Path(arg)/'source.json').read_text())
        with np.load(Path(arg)/'measurements.npz',allow_pickle=False) as a:
            assert np.array_equal(a['ids'],np.arange(meta['starts']))
            digests=set()
            for i in range(meta['starts']):
                verify(arg,i)
                name=Path(arg)/f'all/structure-{i:03}.npz'
                with np.load(name,allow_pickle=False)as f:
                    digests.add(hashlib.sha256(f['x'].tobytes()).hexdigest())
                    for v in ('raw','group','cage','transfer'):
                        if v+'_W' not in f:continue
                        for k in ('W','Q','D','M','B_D','a1'):
                            key=v+'_'+k
                            if key in a:same(f[key],a[key][i])
                            if k in ('W','D'):same(f[key].mean(),a['mean_MD_'+key][i])
            assert len(digests)==meta['starts']
            print('All',len(digests),'distinct coordinate panels reproduce the inputs to the decision tests.')
