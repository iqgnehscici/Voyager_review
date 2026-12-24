"""Exact comparisons for G6. Only derived, non-coordinate data needed. See protocol 31."""
from pathlib import Path
from decimal import Decimal,localcontext
from fractions import Fraction as F
import math,json,csv,sys,functools
import numpy as np
OUT=Path("results/ranks")
K=4096
NS=[3277,819]
MS=[1638,410]
C=math.lcm(*NS)
BETS=(5,10,18,20)
GATES=(100,920)
KINDS=('binary','smooth','relative')
STATES=['04685','056']
def read(t):
    with np.load(OUT/f"T{t}.npz",allow_pickle=False) as z:
        ids=z['id'];species=z['species'];cells=z['cells8']
        rank=z['rank'];half=z['half']
        rel=np.unpackbits(z['relative'],axis=-1)
        hr=np.unpackbits(z['halfrel'],axis=-1)
    assert np.array_equal(ids,np.arange(16)*25+19)
    assert species.shape==cells.shape==(16,K) and cells.max()<512
    assert rank.shape==rel.shape==(16,24,K) and half.shape==hr.shape==(2,8,K)
    for j in range(16):
        assert np.bincount(species[j]).tolist()==NS
        for h,r in ([(rank[j],rel[j])]+([(half[j],hr[j])] if j<2 else [])):
            for g,n in enumerate(NS):
                ix=species[j]==g
                assert (np.sort(h[:,ix],axis=1)==np.arange(1,n+1)).all()
                assert (r[:,ix].sum(axis=1)==MS[g]).all()
    return ids,species,cells,rank,rel,half,hr
def score_vectors(z,rank,rel,kind):
    if kind=='smooth':
        # Rank offsets cancel in every difference.
        return rank.astype(np.int64)*(C//np.array(NS)[z])[None,:],C
    h=rank<=np.array(MS)[z] if kind=='binary' else rel
    return h.astype(np.int64),1
def grid(cells,d):
    return np.ravel_multi_index(np.array(np.unravel_index(cells,(8,)*3))//(8//d),(d,)*3)
def pair(X,q,d,unit):
    m,n=X.shape
    assert n==K and X.dtype==np.int64 and np.max(np.abs(X))<=unit and not np.ptp(X.sum(axis=1))
    # Scores and regional aggregates are exactly representable as binary64 integers.
    i,j=np.triu_indices(m,1)
    assert K*unit<2**53 and K*unit**2<2**63
    S=np.square(X[i]-X[j]).sum(axis=1)
    Y=np.array([np.bincount(q,weights=r,minlength=d**3) for r in X],np.int64)
    assert np.array_equal(Y.sum(1),X.sum(1))
    # Accumulate W in Python big integers, also for coarse grids.
    W=(np.array(Y[i]-Y[j],dtype=object)**2).sum(axis=1)
    limit=6*K*unit**2
    U=np.array([min(w,limit) for w in W],dtype=np.int64)
    assert 0<=S.min()<=S.max()<=K*unit**2 and (unit==1 or 3*int(S.max())<=K*unit**2)
    def mat(v):
        p=np.zeros((m,m),dtype=v.dtype)
        p[i,j]=v;p[j,i]=v
        return p
    den=unit**2
    stats=dict(W=sum(W.tolist())/(len(W)*den),S=sum(S.tolist())/(len(W)*den),
               U=sum(U.tolist())/(len(W)*den),prop_clipped=float((W>limit).mean()))
    for name,Z in [('S',X),('W',Y)]:
        assert math.isclose(stats[name],2*(Z/unit).var(axis=0,ddof=1).sum(),rel_tol=2e-12,abs_tol=1e-9)
    return mat(U),mat(S),stats
def iid(z,q,kind):
    if kind=='relative':return None
    V=I=0.
    for j,n in enumerate(NS):
        v=(MS[j]/n)*(1-MS[j]/n) if kind=='binary' else (1-1/n**2)/12
        I+=n*v
        c=np.bincount(q[z==j])
        V+=float(sum(c*(n-c)))*v/(n-1)
    return V/I
def avg(rows):
    out={k:float(np.mean([r[k] for r in rows])) for k in ('W','S','U','prop_clipped')}
    if out['S']>0:
        out.update(gamma=out['W']/out['S'],cap=out['U']/out['S'],I=out['S']/2.)
    else:out.update(gamma=None,cap=None,I=0.)
    return out
def matches(t,k):
    rng=np.random.Generator(np.random.PCG64([621213,int(t),int(k),2]))
    p=np.array([rng.permutation(24).reshape(12,2) for _ in range(32)])
    assert np.all(np.sort(p.reshape(32,24))==np.arange(24))
    return p.transpose(2,0,1)
def gather(t,d,kind,inp):
    ids,species,cells,rank,rel,half,hr=inp
    dat=[];table=[];a=[];b=[];aux=[]
    for j,k in enumerate(ids):
        q=grid(cells[j],d)
        z=species[j]
        x,unit=score_vectors(z,rank[j],rel[j],kind)
        U,S,r=pair(x,q,d,unit)
        u,v=matches(t,k)
        dat.append((U[u,v],S[u,v]))
        table.append(dict(T=t,id=int(k),d=d,observable=kind,
                          exchangeable_gamma=iid(z,q,kind),**avg([r])))
        if j<2:
            a.append(pair(x[:8],q,d,unit)[2])
            x,_=score_vectors(z,half[j],hr[j],kind)
            b.append(pair(x,q,d,unit)[2])
            for label,row in [('primary8',a[-1]),('half8',b[-1])]:
                aux.append(dict(T=t,id=int(k),d=d,observable=kind,method=label,**avg([row])))
    U,S=[np.asarray(x) for x in zip(*dat)]
    assert U.shape==S.shape==(16,32,12)
    full=avg(table);first=avg(a);second=avg(b)
    shift=second['cap']-first['cap'] if first['cap'] is not None and second['cap'] is not None else None
    stats=dict(T=t,d=d,observable=kind,exchangeable_gamma=float(np.mean([r['exchangeable_gamma'] for r in table]))
                if kind!='relative' else None,**full,
                step8=first['cap'],half8=second['cap'],shift=shift,flag=abs(shift)>.15 if shift is not None else True)
    return (U,S,unit),table,stats,aux
def exact(inp,side,u):
    U,S,unit=inp
    num,den=u.numerator,u.denominator
    smooth=unit!=1
    assert u>0
    if side=='lower':
        z=3 if smooth else 1
        val=z*(den*U.astype(object)-num*S.astype(object))
        scale=num*K*unit**2
    else:
        assert side=='upper'
        val=num*S.astype(object)-den*U.astype(object)
        scale=den*6*K*unit**2
    assert val.min()>=-scale
    f=20*scale
    arr=val.tolist()
    m,l,r=val.shape
    denominator=(l*f**r)**m*len(BETS)
    numerator=sum(math.prod(sum(math.prod(f+w*x for x in pair) for pair in start) for start in arr) for w in BETS)
    # Independent double-precision check of the product and mixture, in log space.
    x=float(u)
    T=U.astype(float)/(K*unit**2)
    A=S.astype(float)/(K*unit**2)
    arg=(T/x-A)*(3 if smooth else 1) if side=='lower' else (x*A-T)/6
    with np.errstate(divide='ignore'):
        H=np.log(np.maximum(1+arg[...,None,:]*np.asarray(BETS)[:,None]/20,0.)).sum(axis=-1)
    G=(np.logaddexp.reduce(H,axis=1)-math.log(l)).sum(axis=0)
    approx=np.logaddexp.reduce(G)-math.log(len(BETS))
    if numerator:assert abs(approx-(math.log(numerator)-math.log(denominator)))<1.e-8
    else:assert approx<-22
    return numerator,denominator
def dec(nd):
    n,d=nd
    with localcontext() as ctx:
        ctx.prec=20
        return str(Decimal(n)/Decimal(d))
def passed(nd,t):
    return nd[0]>=t*nd[1]
def invert(inp,side):
    scale=1000000
    @functools.lru_cache(None)
    def at(num):
        return exact(inp,side,F(num,scale))
    def left(j,t):
        return passed(at(j),t)==(side=='lower')
    out={}
    for t in GATES:
        lo,hi=1,scale
        if not left(lo,t):
            out[str(t)]=dict(unresolved_floor=True)
            continue
        while left(hi,t):
            lo,hi=hi,2*hi
            if hi>10*K*scale:break
        if left(hi,t):
            out[str(t)]=dict(unresolved_ceiling=True)
            continue
        while hi>lo+1:
            j=(lo+hi)//2
            if left(j,t):lo=j
            else:hi=j
        assert left(lo,t) and not left(hi,t)
        minmax=lo if side=='lower' else hi
        out[str(t)]=dict(lo=lo/scale,hi=hi/scale,e_lo=dec(at(lo)),e_hi=dec(at(hi)),
                          certified=minmax/scale,**({'share':dec((minmax-scale,minmax))} if side=='lower' and minmax>=scale else {}))
    return out
def check(inp,side,u):
    nd=exact(inp,side,u)
    return dict(tested=str(u),score=dec(nd),test=[passed(nd,t) for t in GATES])
def trial():
    from rank_export import ranks
    q=np.arange(K)%64
    z=np.arange(K)>=3277
    z=z.astype(int)
    s=np.arange(K).astype(float);R=ranks(np.zeros((K,3)),z)
    assert np.array_equal(R,np.r_[np.arange(1,3278),np.arange(1,820)])
    assert np.array_equal(ranks(np.tile(s[:,None],(1,3)),z),R)
    H=np.stack([R,np.array(NS)[z]+1-R]*12)
    x,unit=score_vectors(z,H,None,'smooth')
    U,S,b=pair(x,q,4,unit)
    assert b['W']>=0 and S[0,1]==sum((n**2-1)*(C//n)**2*n//3 for n in NS)
    assert 0<iid(z,q,'smooth')<1
    for side in ['lower','upper']:
        # No-change experiment.
        z0=np.zeros((16,32,12),dtype=np.int64)
        for u in [F(2),F(31,10)]:
            n,d=exact((z0,z0,1),side,u)
            assert n==d
        # Two equally frequent rows, checked against a direct rational mixture.
        h=np.array([[[0,256],[128,64]],[[0,2048],[1024,512]]],dtype=np.int64)
        k=h[:,::-1,:]
        def manual(x,y):
            L=(F(int(x),2)-int(y))/K if side=='lower' else F(int(2*y-x),6*K)
            return L
        value=sum(math.prod(sum(math.prod(1+F(w,20)*manual(x,y) for x,y in zip(xs,ys))
                                       for xs,ys in zip(xj,yj))/2 for xj,yj in zip(h,k)) for w in BETS)/4
        assert F(*exact((h,k,1),side,F(2)))==value
    a=np.full((16,32,12),K//2,dtype=np.int64)
    lo=invert((4*a,a,1),'lower');hi=invert((4*a,a,1),'upper')
    for g in GATES:
        assert lo[str(g)]['hi']<4<hi[str(g)]['lo']
    ids=np.arange(16)*25+19
    rel=(H<=np.array(MS)[z][None,:]).astype(np.uint8)
    inp=ids,np.tile(z,(16,1)),np.tile(np.arange(K)%512,(16,1)),np.tile(H,(16,1,1)),np.tile(rel,(16,1,1)),np.tile(H[:8],(2,1,1)),np.tile(rel[:8],(2,1,1))
    for name in KINDS:
        for d in [2,4,8]:
            arrays,table,r,aux=gather('056',d,name,inp)
            assert len(table)==16 and len(aux)==4 and not r['flag'] and r['shift']==0
            for s in ['lower','upper']:assert exact(arrays,s,F(2))[0]>=0
    print('G6 test OK. Ties, reverse order, paired moments, uniform rank reference, both mixtures and inversion.')
def csvfile(name,rows):
    with (OUT/name).open("w") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader();w.writerows(rows)
def run():
    data={};summary=[];table=[];audit=[]
    for t in STATES:
        inp=read(t)
        for d in (2,4,8):
            for kind in KINDS:
                data[t,d,kind],rows,agg,extra=gather(t,d,kind,inp)
                table+=rows;summary.append(agg);audit+=extra
    cases=[(0,'binary','lower',F(2)),(0,'smooth','lower',F(2)),(1,'binary','upper',F(31,10)),
           (1,'binary','lower',F(2)),(0,'relative','lower',F(2))]
    res=[]
    for i,kind,side,u in cases:
        inp=data[STATES[i],4,kind]
        e=dict(T=STATES[i],kind=kind,side=side,**check(inp,side,u),brackets=invert(inp,side))
        if not res:e['nested4']=check(inp,side,F(4))
        res.append(e)
        print(e,flush=True)
    gap={}
    for t in GATES:
        a=res[0]['brackets'][str(t)].get('certified')
        b=res[2]['brackets'][str(t)].get('certified')
        if a is not None and b is not None:
            diff=F(str(a))-F(str(b))
            gap[str(t)]=dict(capped_gap=float(diff),above_point_six=diff>F(3,5))
    out=dict(thresholds=GATES,rows=res,gap=gap)
    (OUT/'decision.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
    csvfile('starts.csv',table);csvfile('summary.csv',summary);csvfile('paired.csv',audit)
    print('gap',gap)
if __name__=='__main__':
    trial() if '--test' in sys.argv else run()

