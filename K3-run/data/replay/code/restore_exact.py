"""T20A and D: exact counts in Z[sqrt 3] without an FFT. No floating comparison of signs."""
import math,itertools as it,hashlib
from functools import lru_cache
from collections import defaultdict
from fractions import Fraction as F
import tricolor
from tricolor import *
tricolor.OUT=Path('results/flow')
from gridlaw import geom
@lru_cache(None)
def fact(n):return math.factorial(n)
def P(a,b):return (a[0]*b[0]+3*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def evaluate(x,den):return float(F(x[0],den))+float(F(x[1],den))*sqrt(3)
def pos(x):
    a,b=x
    if a>=0 and b>=0:return True
    if a<=0 and b<=0:return False
    return (a*a>3*b*b)==(a>0)
def scale(v,k):return (v[0]*k,v[1]*k)
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def pulse(n,g):
    # relative mass (a+b sqrt3)/18 of a primary, a non-primary even and an odd atom
    params={0:((4,4),(4,-2),(2,0)),.5:((3,5),(3,-1),(3,-1)),1:((6,4),(6,-2),(0,0))}
    states={(0,0,0,0):(1,0)}
    a,b,c=params[g]
    for t in range(n):
        d=defaultdict(lambda:(0,0))
        for j,delta in enumerate(D[:,:2,:2].reshape(6,4).tolist()):
            w=c if j>=3 else (a if j==t%3 else b)
            for x,y in states.items():
                z=tuple(l+m for l,m in zip(x,delta))
                d[z]=add(d[z],P(y,w))
        states=dict(d)
    return states,18**n
@lru_cache(None)
def conditional(r,c):
    # output assignment to three destination cells with fixed counts of source colors r
    d={}
    for a in range(min(c[0],r[0])+1):
        for b in range(min(c[0]-a,r[1])+1):
            for l in range(min(r[0]-a,c[1])+1):
                for m in range(min(c[1]-l,r[1]-b)+1):
                    q=(a,b,c[0]-a-b,l,m,c[1]-l-m,r[0]-a-l,r[1]-b-m,r[2]-c[0]-c[1]+a+b+l+m)
                    if min(q)<0:continue
                    f,v=divmod(math.prod(fact(k) for k in r+c),math.prod(fact(k) for k in q))
                    assert v==0
                    d[(a,b,l,m)]=f
    assert sum(d.values())==fact(sum(r))
    return d
def convolve(a,b):
    q=defaultdict(int)
    for (w,x,y,z),p in a.items():
        for (i,j,k,l),r in b.items():
            q[(i+w,j+x,k+y,l+z)]+=p*r
    return dict(q)
@lru_cache(None)
def lawkernel(t,n,m):
    r=rows(t,n)
    d=[conditional(row,col) for row,col in zip(r,m)]
    return convolve(convolve(d[0],d[1]),d[2])
def rows(t,n):
    a,b,c,d=t
    return ((a,b,n-a-b),(c,d,n-c-d),(n-a-c,n-b-d,a+b+c+d-n))
def flow(x,n,m):
    d=defaultdict(lambda:(0,0))
    for t,w in x.items():
        for k,p in lawkernel(t,n,m).items():
            d[k]=add(d[k],scale(w,p))
    return dict(d)
def signed(d,e):
    return {k:add(d.get(k,(0,0)),scale(e.get(k,(0,0)),-1)) for k in d.keys()|e.keys()}
def values(y,n):
    a,b,c,d=y
    v=sum((k-n//3)**2 for row in rows(y,n) for k in row)
    z=3*(3*(a*d-b*c)+n*(b+c-a-d))
    # det Z=z/n
    return z,(2*n*n-3*v*n+z*z)
def expect(d,n):
    s=u=v=(0,0)
    for x,y in d.items():
        a,b=values(x,n)
        s=add(s,y);u=add(u,scale(y,a));v=add(v,scale(y,b))
    return s,u,v
def unpack(t):
    n,g,h=t
    if h is None:return
def statmean(x):
    a,b=x
    return a+b*sqrt(3)
def checks(n):
    mats=geom(n)[1].astype(int).tolist()
    qs=[(a,b,c,d) for a,b,_,c,d,*k in mats]
    uniform={t:(fact(n)**6//math.prod(fact(y) for r in rows(t,n) for y in r),0) for t in qs}
    assert expect(uniform,n)[0]==(fact(3*n),0)
    Dref,base=pulse(n,0)
    m=((n//3,)*3,)*3
    assert flow(uniform,n,m)=={k:scale(v,fact(n)**3) for k,v in uniform.items()}
    for x in qs:
        for y,v in lawkernel(x,n,m).items():
            assert v*uniform[x][0]==uniform[y][0]*lawkernel(y,n,m)[x]
    allrows=[];cache={}
    for g in (.5,1):
        d,den=pulse(n,g)
        assert den==base and expect(d,n)[0]==(base,0)
        diff=signed(d,Dref);e0=expect(diff,n)
        rho=(-1,1) if g==.5 else (2,0) # twice the amplitude
        k=add(scale(P(rho,rho),n-1),scale(rho,2))
        assert e0[1]==scale(rho,den*n)
        assert scale(e0[2],4)==scale(k,6*n*den)
        backup=diff
        for h in range(5):
            s,u,v=expect(diff,n)
            assert s==(0,0)
            assert h==0 or u==(0,0)
            assert scale(v,(9*(n-1)**2)**h*base)==scale(e0[2],2**h*den)
            dist=(0,0)
            for p in diff.values():
                dist=add(dist,p if pos(p) else scale(p,-1))
            cache[(g,h)]=np.array([evaluate(diff.get(t,(0,0)),den) for t in qs])
            allrows.append(dict(n=n,g=g,depth=h,geometry='uniform',denom=2*den,numer=dist[0],
             numer_sqrt3=dist[1],TV=evaluate(dist,2*den),area=evaluate(u,2*den*n),
             quartic=evaluate(v,den*n*n),atoms=len(diff),stationary_exact=True))
            if h<4:diff=flow(diff,n,m);den*=fact(n)**3
        for sg in (1,-1):
            B=np.array([[1,-1,0],[0,1,-1],[-1,0,1]])
            if sg<0:B=B[[1,0,2]]
            M=tuple(tuple(col) for col in (B+n//3).T.tolist())
            delta=flow(backup,n,M);mass=base*fact(n)**3
            a,u,v=expect(delta,n)
            assert a==(0,0)
            assert scale(u,n*n)==scale(e0[1],3*sg*fact(n)**3)
            dist=(0,0)
            for p in delta.values():dist=add(dist,p if pos(p) else scale(p,-1))
            allrows.append(dict(n=n,g=g,depth=1,geometry='B'+str(sg),denom=2*mass,numer=dist[0],
             numer_sqrt3=dist[1],TV=evaluate(dist,2*mass),area=evaluate(u,2*mass*n),
             quartic=evaluate(v,mass*n*n),atoms=len(delta),stationary_exact=''))
    return allrows,cache
if __name__=='__main__':
    allrows=[]
    for n in [3,6]:
        rec,vec=checks(n)
        allrows+=rec
        print('exact verified',n,len(rec),max(abs(z.sum()) for z in vec.values()))
    write('integer.csv',allrows)
