"""T22. Ordered distinct marks coarsened to their count table. Integer oracle through six marks.
A pulse is a product of finite polynomials over Z[sqrt(3)]. A bath draws the desired
number of distinct slots from each column without replacement. Exact contrasts under
the two arms, even for signals well below double precision.
"""
from restore_exact import *
from functools import lru_cache
from math import factorial as fac,comb,perm
from collections import Counter
from decimal import Decimal,localcontext
import tricolor,time
tricolor.OUT=Path('results/flow')
SIZES=(3,6,9,12,18,24,36,45)
S=tuple(it.permutations(range(3)))
t9=(0,)*9
@lru_cache(None)
def rep(x):
    return min(tuple(x[3*i+j] for i in p for j in q) for p in S for q in S)
def table0(delta):
    return tuple((delta>>(3*i))&7 for i in range(9))
def one(s,g):
    # coefficient indices are base 8. Truncate degree >6.
    f=defaultdict(lambda:(0,0))
    for j,t in enumerate(D.reshape((6,9))):
        a,b,c=((4,4),(4,-2),(2,0)) if not g else ((6,4),(6,-2),(0,0))
        w=c if j>=3 else a if j==s else b
        x=[1<<(3*int(i)) for i in np.flatnonzero(t)]
        for k in range(4):
            for y in it.combinations(x,k):
                z=k,sum(y);f[z]=add(f[z],w)
    return [(k,t,p) for (k,t),p in f.items() if p!=(0,0)]
def pulse_sequence(g):
    states=[{0:(1,0)}]+[{} for _ in range(6)]
    for n in range(1,max(SIZES)+1):
        f=one((n-1)%3,g)
        u=[defaultdict(lambda:(0,0)) for _ in range(7)]
        for j,b,p in f:
            for k in range(7-j):
                y=u[j+k]
                for a,v in states[k].items():
                    y[a+b]=add(y[a+b],P(v,p))
        if n in SIZES:
            yield {k:{table0(t):v for t,v in u[k].items()} for k in range(1,7)}
        states=u
def aggregate(x):
    y=defaultdict(lambda:(0,0))
    for t,a in x.items():
        if a!=(0,0):
            i=rep(t);y[i]=add(y[i],a)
    return dict(y)
def samebrute(n):
    # Independent full table integer propagation then direct margin extraction
    x,den=pulse(n,1)
    d=signed(x,pulse(n,0)[0]);m=((n//3,)*3,)*3
    record={}
    for h in (1,2):
        d=flow(d,n,m);den*=fac(n)**3
        a=defaultdict(lambda:(0,0))
        for z,w in d.items():
            if w==(0,0):continue
            raw=sum(rows(z,n),())
            for t in it.product(*(range(1+min(v,6)) for v in raw)):
                if sum(t)>6 or sum(t)<1:continue
                g=math.prod(comb(v,o) for v,o in zip(raw,t))
                a[t]=add(a[t],scale(w,g))
        for k in range(1,7):
            b={t:v for t,v in a.items() if sum(t)==k and v!=(0,0)}
            record[k,h]=b,den*comb(3*n,k)
    return record
def wsum(x):
    a=b=0
    for v in x.values():a+=v[0];b+=v[1]
    return a,b
@lru_cache(None)
def single(r,n,k):
    # Enumerate the new destination choices of at most k carriers from a single old cell
    u=sum(r)
    if u>n:return {}
    v=perm(n,min(n,k))//perm(n,u)
    z={}
    cols=sum(((j,)*a for j,a in enumerate(r)),())
    for bins in it.product(range(3),repeat=u):
        t=[0]*9
        for i,j in zip(bins,cols):t[3*i+j]+=1
        t=tuple(t)
        x=v*math.prod(perm(n//3,bins.count(i)) for i in range(3))
        if x:z[t]=z.get(t,0)+x
    assert sum(z.values())==perm(n,min(n,k))
    return z
def outweights(x,n,k):
    m=[single(x[3*i:3*i+3],n,k) for i in range(3)]
    d=Counter()
    for (a,w),(b,u),(c,v) in it.product(*(e.items() for e in m)):
        t=rep(tuple(i+j+l for i,j,l in zip(a,b,c)))
        d[t]+=w*u*v
    return d
def stationary(t,n,k):
    v=fac(k)//math.prod(fac(x) for x in t)
    r=math.prod(perm(n,sum(t[j::3]))*perm(n,sum(t[3*j:3*j+3])) for j in range(3))
    return v*r
def all_cells(k):
    for a in it.combinations_with_replacement(range(9),k):
        yield tuple(a.count(i) for i in range(9))
def exact_number(x,d):
    return (Decimal(x[0])+Decimal(3).sqrt()*Decimal(x[1]))/Decimal(d)
def norm(a,sd,den):
    p=Decimal(0);u=Decimal(0)
    for k,v in a.items():
        b=exact_number(v,den)
        u+=abs(b)
        if b:p+=b*b/Decimal(sd[k])
    return float(p),float(u/2)
def bottom():
    out=[];tm=time.monotonic()
    for n,x0,x1 in zip(SIZES,pulse_sequence(0),pulse_sequence(1),strict=True):
        N=3*n;L=F(2,9*(n-1)**2)
        exact=samebrute(n) if n<=6 else {}
        for k in range(1,7):
            dd=comb(N,k)*18**n
            assert wsum(x0[k])==wsum(x1[k])==(dd,0)
            delta=signed(x1[k],x0[k])
            sk=aggregate(delta)
            sd=Counter()
            for t in all_cells(k):
                r=stationary(t,n,k)
                if r:sd[rep(t)]+=r
            stot=perm(N,k)**2;assert stot==sum(sd.values())
            stepden=perm(n,min(n,k))**3
            b=F(perm(k,4),perm(N,4))
            Fmap={t:outweights(t,n,k) for t in sd}
            assert all(sum(m.values())==stepden for m in Fmap.values())
            # All output laws after orthogonal restoration are S3 x S3 invariant.
            # Validate stationarity and all representative aggregate weights.
            zz=Counter()
            for x,r in sd.items():
                for t,p in Fmap[x].items():zz[t]+=r*p
            assert all(zz[t]==s*stepden for t,s in sd.items())
            raw_tv=float(sum(abs(exact_number(y,dd)) for y in delta.values())/2)
            for h in (1,2):
                u=defaultdict(lambda:(0,0))
                for t,w in sk.items():
                    if w!=(0,0):
                        for o,p in Fmap[t].items():u[o]=add(u[o],scale(w,p))
                dd*=stepden;sk=dict(u)
                assert wsum(sk)==(0,0)
                if k<4:assert all(a==(0,0) for a in sk.values())
                else:assert any(a!=(0,0) for a in sk.values())
                if exact:
                    a,d=exact[k,h]
                    for t,w in a.items():
                        if k<4:assert w==(0,0)
                        # Symmetry of every full marginal is also checked via orbit size.
                        assert scale(w,sd[rep(t)]*dd)==scale(sk.get(rep(t),(0,0)),stationary(t,n,k)*d)
                    raw=aggregate(a)
                    assert all(scale(raw.get(t,(0,0)),dd)==scale(sk.get(t,(0,0)),d) for t in sd)
                val,tv_h=norm(sk,sd,dd)
                chi=val*stot
                out.append(dict(n=n,N=N,h=h,k=k,states=len(sd),stationary=True,integer_exact=True,
                    direct_equal=True if exact else '',preTV=raw_tv,postTV=tv_h,
                    norm2_eq=chi,b4=float(b),factor=float(L**(2*h)*b),
                    coef=chi/float(L**(2*h)*b) if k>=4 else '',
                    relative=chi/float(3*L**(2*h)*b) if k>=4 else ''))
        print(n,'n; time',round(time.monotonic()-tm,2),'k6',out[-1]['coef'],flush=True)
    return out
if __name__=='__main__':
    with localcontext() as ctx:
        ctx.prec=180
        x=bottom()
    write('marked.csv',x)
    target=[r['coef'] for r in x if r['n']==45 and r['k']>=4]
    report('marked.json',dict(checked=len(x),blind=sum(r['postTV']==0 and r['k']<4 for r in x),
        direct=sum(r['direct_equal']==True for r in x),targets=target,passed=sum(abs(t-3)<=.75 for t in target)))
