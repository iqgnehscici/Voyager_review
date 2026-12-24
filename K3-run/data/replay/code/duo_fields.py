"""Blind readout. The score functions have no access to the correct pairing.
Integer cell arithmetic, including tie decisions for the cosine comparison.
Public ranks are not required for replay from the compact cross-products.
"""
import math,itertools,hashlib
import numpy as np
from fractions import Fraction as F
from pathlib import Path
import csv,json
N=30
NA,NB=3277,819
def write(p,rows):
    with Path(p).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def centered(L,xyz,ranks):
    n=ranks.shape[1]
    assert L>=1 and ranks.shape==(N,n) and len(xyz)==n
    assert np.all(xyz>=0) and np.all(xyz<L)
    j=np.ravel_multi_index(xyz.T,(L,)*3)
    u,idx,size=np.unique(j,return_inverse=True,return_counts=True)
    # Matrix[row=launch, col=occupied cell]. Constant rank centering cancels.
    raw=np.array([np.bincount(idx,weights=y,minlength=len(u)) for y in ranks],np.int64)
    assert np.all(raw.sum(axis=1)==n*(n+1)//2)
    out=N*raw-raw.sum(axis=0)
    assert np.all(out.sum(axis=0)==0) and np.all(out.sum(axis=1)==0)
    assert np.max(np.abs(out).sum(axis=1))<=N*n*(n-1)
    assert (N*n*(n-1))**2<2**63
    return u,out,size
def pair(L,xyz,ranks,z,order):
    # order selects the B releases. No pairing is disclosed in the two inputs to dots().
    assert np.array_equal(np.sort(order),np.arange(N))
    return centered(L,xyz[z==0],ranks[:,z==0]), centered(L,xyz[z==1],ranks[:,z==1][order])
def dots(L,left,right,shift):
    X,A,g=left
    Y,B,h=right
    sx=dict(none=(0,0,0),far=(L//2,)*3,near=(1,0,0))[shift]
    Y=np.ravel_multi_index((np.array(np.unravel_index(Y,(L,)*3))+np.array(sx)[:,None])%L,(L,)*3)
    _,a,b=np.intersect1d(X,Y,assume_unique=True,return_indices=True)
    S=A[:,a]@B[:,b].T
    assert not S.sum(axis=1).any() and not S.sum(axis=0).any()
    return (S,(A*A).sum(axis=1),(B*B).sum(axis=1),len(a),int(g[a]@h[b]))
def choices(S,right_norm,cos=False):
    """Returns uniform support of the winning tie set, not launch indices."""
    if not cos:
        return (S==S.max(axis=1,keepdims=True))
    K=np.zeros(S.shape,bool)
    for r,row in enumerate(S):
        if not row.any():K[r]=True;continue
        # There must be a positive entry because row sums are zero.
        candidates=np.flatnonzero(row>0)
        high=int(candidates[0])
        for i in candidates:
            if int(row[i])**2*int(right_norm[high])>int(row[high])**2*int(right_norm[i]):high=int(i)
        for i in candidates:
            K[r,i]=int(row[i])**2*int(right_norm[high])==int(row[high])**2*int(right_norm[i])
        assert K[r].any()
    return K
def evaluate(rec,order):
    S,a,b,overlap,total=rec
    # Validate the blinded output, then unseal the answer key only in this scorer.
    raw,cos=choices(S,b),choices(S,b,True)
    assert S.shape==(N,N) and len(order)==N
    I=np.argsort(order)
    T=S[:,I]
    assert np.array_equal(choices(T,b[I]),raw[:,I])
    assert np.array_equal(choices(T,b[I],True),cos[:,I])
    assert np.all(S.sum(axis=0)==0) and np.all(S.sum(axis=1)==0)
    def accuracy(H):
        return sum(F(int(hit),int(nt)) for hit,nt in zip(H[np.arange(N),I],H.sum(axis=1)))/N
    win=accuracy(raw);winC=accuracy(cos)
    vA=F(2*sum(map(int,a)),(N-1)*(N*NA)**2)
    vB=F(2*sum(map(int,b)),(N-1)*(N*NB)**2)
    inner=F(int(T.trace()),(N-1)*N**2*NA*NB)
    vAB=vA+vB+4*inner
    assert vAB>=0
    norm=sum(int(z)**2 for z in S.ravel())
    Z=math.sqrt(N-1)*int(T.trace())/math.sqrt(norm) if norm else 0.
    # Explicit score difference and variance after uniformly random matching.
    average=F(int(T.trace()),N**3*NA*NB)
    wrong=F(sum(int(T[i,j]) for i,j in itertools.permutations(range(N),2)),N**3*(N-1)*NA*NB)
    assert average-wrong==inner
    return dict(p=float(win),p_exact=str(win),p_cos=float(winC),ties=int(np.sum(raw.sum(axis=1)>1)),
                cells=int(overlap),contacts=int(total),AB=float(vAB),A=float(vA),B=float(vB),
                delta=float(4*inner),frac=float(4*inner/vAB) if vAB>0 else '',z=Z,
                advantage=float(inner),permutation_sd=math.sqrt(norm/(N-1))/(N*N*NA*NB))
def key(t,name):
    return np.random.Generator(np.random.PCG64([621524,int(t),int(name)])).permutation(N)
def together(rows):
    k=['T','view','m','shift']
    out=[]
    for code in dict.fromkeys(tuple(r[a] for a in k) for r in rows):
        R=[r for r in rows if code==tuple(r[a] for a in k)]
        W=sum(r['AB'] for r in R)
        x=dict(zip(k,code));x['starts']=len(R)
        for a in ['p','p_cos','ties','cells','contacts','AB','A','B','delta','z','advantage']:
            x[a]=math.fsum(r[a] for r in R)/len(R)
        x['fraction']=math.fsum(r['delta'] for r in R)/W if W>0 else ''
        out.append(x)
    return out
def develop():
    root=Path('results/duo_dev');root.mkdir(exist_ok=True,parents=True)
    rows=[]
    for d in csv.DictReader(open('results/reserved/starts.csv')):
        t,name=d['T'],int(d['id'])
        with np.load(f'data/public_ranks/T{t}_{name}.npz',allow_pickle=False) as f:
            rank=f['rank'];z=f['species'];cell=f['cells'];info=json.loads(str(f['meta']))
            assert hashlib.sha256(np.ascontiguousarray(rank).view(np.uint8)).hexdigest()==info['sha_rank']
        xyz=np.array(np.unravel_index(cell.astype(int),(4,)*3)).T
        order=key(t,name)
        for m in [1,2,4]:
            A,B=pair(m,xyz//(4//m),rank,z,order)
            for shift in (['none'] if m==1 else ['none','far','near']):
                rec=dots(m,A,B,shift);r=evaluate(rec,order)
                if shift=='none' and m==4:assert abs(r['AB']-float(d['W']))<1.e-8
                if m==1:assert r['AB']==0 and r['p_exact']=='1/30'
                rows.append(dict(T=t,id=name,view='last',m=m,shift=shift,**r))
    write(root/'start.csv',rows)
    write(root/'summary.csv',together(rows))
if __name__=='__main__':develop()

