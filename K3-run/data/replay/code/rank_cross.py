"""G6B. Finite-order comparisons, exact inversions, variance-budget test and edge-energy accounting."""
import numpy as np
from pathlib import Path
from fractions import Fraction as F
import functools,math,json,sys,csv
import rank_analysis as g
H=10**6
OUT=Path("results/crosspairs")
T=(100,120,920,940)
def star(h):
    # Maximal normalized comparison star. The smallest nonzero center has the largest root.
    x=sorted(int(y) for y in h if y)
    if len(x)<=1:return 0
    n=sum(x)
    ct={k:x[1:].count(k) for k in set(x[1:])}
    def up(t):
        if t*n<=H*x[-1]:return False
        return sum(F(k*m*H,t*n-k*H) for k,m in ct.items())<=1
    lo,hi=0,2*H
    while hi>lo+1:
        m=(lo+hi)//2
        if up(m):hi=m
        else:lo=m
    assert up(hi) and not up(hi-1)
    return hi
def inversions(a):
    """Exact discordances of a permutation of range(len(a)). Python integer bit sets."""
    s=k=0
    for i in a:
        k+=(s>>i).bit_count()
        s|=1<<i
    return k
def dis(rank,classes=None):
    """A row is a launch, columns name particles. Within every class order by the first launch."""
    m,n=rank.shape
    within=np.argsort(rank if classes is None else classes[None,:]*(n+1)+rank,axis=1)
    inv=within.argsort(axis=1)
    i,j=np.triu_indices(m,1)
    aa=inv[j[:,None],within[i]]
    return np.array([inversions(x) for x in aa.tolist()],np.int64)
def direct(h,q):
    a,b=h[:2]
    return sum(int(np.count_nonzero((q[i+1:]!=q[i]) & ((a[i+1:]<a[i])!=(b[i+1:]<b[i])))) for i in range(len(a)))
def decomp(h,q,d,allK):
    """K/n decomposed into between-cell potential, internal potential, cycles."""
    m,n=h.shape
    i,j=np.triu_indices(m,1)
    counts=np.bincount(q,minlength=d**3)
    occ=np.nonzero(counts)[0]
    assert len(occ)>=2
    factor=star(counts)
    neligible=(n*n-int(counts@counts))//2
    kd=allK-dis(h,q)
    assert 0<=kd.min()<=kd.max()<=neligible and int(kd[0])==direct(h,q)
    # within-cell rank starts at 1 inside each cell. Cross-cell divergence is the difference of these adjusted quantities.
    local=np.empty_like(h,dtype=np.int64)
    for b in occ:
        local[:,q==b]=np.argsort(np.argsort(h[:,q==b],axis=1),axis=1)+1
    level=h.astype(np.int64)-local
    v=level[i]-level[j]
    assert np.all(v.sum(1)==0)
    cell=np.array([np.bincount(q,weights=x,minlength=d**3) for x in level],dtype=np.int64)
    old=np.array([np.bincount(q,weights=x,minlength=d**3) for x in h],dtype=np.int64)
    assert np.all((cell-old)==(cell-old)[:1])
    c=cell[i]-cell[j]
    between=((c[:,occ]/n)**2/counts[occ]).sum(1)
    inside=((v-c[:,q]/counts[q])**2/(n*(n-counts[q]))).sum(1)
    cycle=kd/n-between-inside
    assert min(cycle)>-1e-8
    w=g.C//n
    return kd.astype(object)*(w*factor*g.C),int(neligible*w*factor*g.C),c*w,dict(
        n=n,occupied=len(occ),lambda_up=factor/H,eligible=neligible,
        K=float(kd.mean()),energy=float(kd.mean()/n),cell=float(between.mean()),within=float(inside.mean()),cycle=float(cycle.mean()))
def one(t,k,species,rank,cells,d,allK,mode):
    m=len(rank);i,j=np.triu_indices(m,1)
    q=g.grid(cells,d)
    components=[]
    D=0;B=0;Y=0
    # D requires more than 64 bits after scaling. Avoid overflowing numpy integer products.
    for s,n in enumerate(g.NS):
        mask=species==s
        kd,b,y,a=decomp(rank[:,mask],q[mask],d,allK[s])
        D=D+kd;B+=b;Y=Y+y
        components.append(dict(T=t,id=k,mode=mode,d=d,species=s,**a))
    W=(Y.astype(object)**2).sum(1)
    U=np.minimum(W,6*g.K*g.C*g.C)*H
    den=g.C*g.C*H
    assert max(D)<=B
    Z,_=g.score_vectors(species,rank,None,'smooth')
    yc=np.array([np.bincount(q,weights=x,minlength=d**3) for x in Z],np.int64)
    assert np.array_equal(Y,yc[i]-yc[j])
    row=dict(T=t,id=k,mode=mode,d=d,D=sum(D.tolist())/(len(i)*den),
             B=B/den,W=sum(W.tolist())*H/(len(i)*den),U=sum(U.tolist())/(len(i)*den),
             prop_clip=float((W>6*g.K*g.C*g.C).mean()))
    def mat(a):
        A=np.zeros((m,m),dtype=object)
        A[i,j]=a;A[j,i]=a
        return A
    return (mat(U),mat(D),B),row,components
def pooled(rows):
    vals={k:float(np.mean([r[k] for r in rows])) for k in ('W','U','D','prop_clip')}
    vals['Xi']=vals['W']/vals['D'] if vals['D'] else None
    vals['cap']=vals['U']/vals['D'] if vals['D'] else None
    return vals
def exact(inp,u):
    U,D,B=inp
    assert u>0 and 0<=D.min()<=D.max()<=B and 0<=U.min()
    a,b=u.numerator,u.denominator
    raw=U*b-D*a
    vals=raw.tolist()
    assert raw.min()>=-B*a
    m,l,r=U.shape
    f=20*B*a
    den=(l*f**r)**m*len(g.BETS)
    num=sum(math.prod(sum(math.prod(f+w*x for x in pair) for pair in start) for start in vals) for w in g.BETS)
    # Independent log-scale check without using scaled raw.
    y=(U.astype(float)/float(u)-D.astype(float))/B
    with np.errstate(divide='ignore'):
        z=np.log(np.maximum(1+y[...,None,:]*np.array(g.BETS)[:,None]/20,0.)).sum(axis=-1)
    v=(np.logaddexp.reduce(z,axis=1)-math.log(l)).sum(axis=0)
    alt=np.logaddexp.reduce(v)-math.log(len(g.BETS))
    if num:assert abs(alt-(math.log(num)-math.log(den)))<1.e-8
    else:assert alt<-22
    return num,den
def invert(inp):
    @functools.lru_cache(None)
    def get(z):return exact(inp,F(z,H))
    out={}
    for target in T:
        lo,hi=1,H
        if not g.passed(get(lo),target):
            out[str(target)]=dict(above_floor=False);continue
        while g.passed(get(hi),target):
            lo,hi=hi,2*hi
            assert hi<100*g.K*H
        while hi>lo+1:
            j=(lo+hi)//2
            if g.passed(get(j),target):lo=j
            else:hi=j
        assert g.passed(get(lo),target) and not g.passed(get(hi),target)
        out[str(target)]=dict(lo=lo/H,hi=hi/H,e_lo=g.dec(get(lo)),e_hi=g.dec(get(hi)),
                              share_a1=g.dec((max(lo-H,0),lo)),share_a2=g.dec((max(lo-2*H,0),lo)))
    return out
def write(name,rows):
    with (OUT/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def process():
    OUT.mkdir(exist_ok=True,parents=True)
    table=[];coeff=[];sums=[];matrix=[]
    for t in g.STATES:
        ids,species,cells,rank,_,half,_=g.read(t)
        for z,k in enumerate(ids):
            for mode,h in [('main',rank[z])]+([('step8',rank[z,:8]),('half8',half[z])] if z<2 else []):
                tot=[dis(h[:,species[z]==s]) for s in range(len(g.NS))]
                for d in (2,4,8):
                    data,row,details=one(t,int(k),species[z],h,cells[z],d,tot,mode)
                    table.append(row);coeff+=details
                    if t==g.STATES[0] and d==4 and mode=='main':
                        u,v=g.matches(t,k)
                        U,D,B=data
                        matrix.append((U[u,v],D[u,v],B))
            print('reduced',t,k,flush=True)
        for d in (2,4,8):
            rows=[r for r in table if r['T']==t and r['d']==d]
            a,b,c=[pooled([r for r in rows if r['mode']==m]) for m in ('main','step8','half8')]
            shift=c['cap']-b['cap'] if b['cap'] is not None and c['cap'] is not None else None
            pieces=[r for r in coeff if r['T']==t and r['d']==d and r['mode']=='main']
            tot={k:sum(x[k] for x in pieces)/16 for k in ('energy','cell','within','cycle')}
            assert math.isclose(tot['cell']+tot['cycle']+tot['within'],tot['energy'],rel_tol=1e-12)
            sums.append(dict(T=t,d=d,**a,**tot,step8=b['cap'],half8=c['cap'],shift=shift,
                             flag=shift is None or abs(shift)>.15))
    U,D,B=zip(*matrix)
    inp=np.array(U,dtype=object),np.array(D,dtype=object),max(B)
    assert inp[0].shape==inp[1].shape==(16,32,12)
    score=exact(inp,F(2))
    decision=dict(targets=list(T),score=g.dec(score),passes=[g.passed(score,t) for t in T],
                  B=max(B)/(H*g.C*g.C),inversion=invert(inp))
    (OUT/'decision.json').write_text(json.dumps(decision,indent=1,allow_nan=False)+'\n')
    write("paired.csv",table);write("decomposition.csv",coeff);write("summary.csv",sums)
    print(decision)
def trial():
    rng=np.random.default_rng(621214)
    assert inversions([3,2,1,0])==6 and star([10]*6)==H
    from itertools import permutations
    worst=0.
    for n in range(3,18):
        for _ in range(7):
            q=rng.integers(0,6,n);ct=np.bincount(q);p=ct/n
            if len(np.unique(q))<2:continue
            l=max(float(np.linalg.eigvalsh(((e-np.eye(len(p))).T*p)@(e-np.eye(len(p))))[-1])
                  for e in np.eye(len(p))[p>0])
            assert -1e-12<=star(ct)/H-l<=1e-6+1e-12
            h=np.array([rng.permutation(n)+1 for _ in range(6)])
            a=dis(h)-dis(h,q)
            i,j=np.triu_indices(len(h),1)
            assert a.tolist()==[direct(h[[y,z]],q) for y,z in zip(i,j)]
            k=decomp(h,q,2,dis(h))[-1]
            # Reference Laplacian pseudoinverse for one pair.
            ii,jj=np.nonzero(np.triu(q[:,None]!=q[None,:],k=1))
            B=(np.eye(n)[ii]-np.eye(n)[jj]).T
            x=(h[0,ii]>h[0,jj]).astype(float)-(h[1,ii]>h[1,jj])
            v=B@x
            cyc=x-B.T@np.linalg.pinv(B@B.T)@v
            worst=max(worst,abs((cyc@cyc)-a[0]+v@np.linalg.pinv(B@B.T)@v))
            assert abs(cyc@cyc+v@np.linalg.pinv(B@B.T)@v-a[0])<1e-9
            vh=dis(h[:2])
            parts=decomp(h[:2],q,2,vh)[-1]
            assert abs(parts['cycle']-cyc@cyc/n)<1e-9
    # Equality for groups of any size a in the first equal cell, other cells fixed.
    for m in (1,3,4,9):
        q=np.repeat(np.arange(4),m)
        for a in range(1,m+1):
            n=len(q);r=np.arange(1,n+1)
            h=np.vstack([r,np.roll(r,a)])
            K=int((dis(h)-dis(h,q))[0])
            inc=np.bincount(q,weights=h[1]-h[0])
            assert K==a*(n-m) and int(inc@inc)==n*a*K
    z=np.array([[[1,0],[1,1]],[[1,1],[0,1]]],dtype=object)
    v=exact((z,z*0,1),F(2))
    assert F(*v)==sum(((1+F(w,40))+(1+F(w,40))**2)**2 for w in g.BETS)/16
    print('G6B synthetic OK. Largest cycle error',worst)
    k=g.K;m=24
    z=np.arange(k)>=g.NS[0];z=z.astype(np.uint8)
    scores=np.hstack([np.array([rng.permutation(x)+1 for _ in range(m)]) for x in g.NS])
    allK=[dis(scores[:,z==s]) for s in (0,1)]
    row=one('056',-1,z,scores,rng.integers(512,size=k),4,allK,'test')
    U,D,B=row[0]
    p,q=g.matches('056',1)
    arr=U[p,q],D[p,q],B
    h=(np.array([arr[0]]*16),np.array([arr[1]]*16),B)
    assert type(h[1].max()) is int and h[1].max()<=B
    assert invert(h)['100']['lo']<1
    print('G6B full dimensions OK')
if __name__=='__main__':
    trial() if '--test' in sys.argv else process()

