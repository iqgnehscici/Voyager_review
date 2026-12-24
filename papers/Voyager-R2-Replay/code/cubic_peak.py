"""T40a. Exact-integer enclosure of the continuum limiting curve C.
All comparisons use Fraction. p_i rounded down to 96 binary places.
"""
from cubic_grid import *
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
import heapq
import numpy as np
from scipy.stats import norm
M=1<<96
U=1<<80
def sqrtup(x):
    return F(isqrt((x.numerator<<200)//x.denominator)+1,1<<100)
def masses(z):
    lam=F(2,3)*z*z
    # w[k]=p^k q^(K-k) K!/k!, homogeneous integers
    p=lam.numerator;q=lam.denominator
    K=10
    while True:
        if K+2<=lam:K+=8;continue
        w=[p**K]
        for k in range(K,0,-1):w.append(w[-1]*k*q//p)
        w.reverse()
        a=(K+1)*(q*(K+2)-p)
        total=sum(w)*a+w[-1]*p*(K+2)
        if w[-1]*p*(K+2)*10**24<=total:break
        K+=3
    b=[(x*a*M)//total for x in w]
    while b[-1]==0:b.pop()
    v=F(sum(b),M)
    assert 0<v<=1 and 1-v<F(1,10**22)
    return lam,b
@lru_cache(maxsize=None)
def bound(z):
    lam,b=masses(z)
    p,q=lam.numerator,lam.denominator
    K=len(b)-1
    D=2*K+1
    pk=[0]*D;nk=[0]*D
    for i,a in enumerate(b):
        for j,c in enumerate(b):
            pk[K+i-j]+=a*c
            nk[K+i-j]+=a*c*i
    total=0;bins=0;check=0
    # All triples of differences (d0,d1,d2) up to common translation.
    # Each ordered pair of successive gaps is one orbit under coordinate permutations.
    for hi in range(D):
        for lo in range(hi+1):
            m=g=0
            for k in range(D-hi):
                a,c,d=pk[k],pk[k+lo],pk[k+hi]
                m+=a*c*d
                g+=nk[k]*c*d+nk[k+lo]*a*d+nk[k+hi]*a*c
            mult=(1 if not hi else (3 if lo in (0,hi) else 6))
            check+=m*mult
            total+=mult*((q*g-3*p*m)**2*U//(m*M**6*q*q))
            bins+=mult
    assert check==sum(b)**6
    deficit=F(M**6-check,M**6)
    tail=sqrtup((3*lam+27*lam**2)*deficit)
    # For a lower bound test the full variational problem on clipped conditional expectations.
    B=3*(K+lam)
    loss=2*B*sqrtup(tail*deficit)+B**2*deficit
    return (F(total,U)-loss)/(256*z),(F(total+bins,U)+tail)/(256*z),K,deficit
def search(tol=F(1,100000)):
    Z=[F(1,8),F(1,4),F(1,2),F(1),F(2),F(4),F(20,3)]
    best=F(1,1024);maxz=F(1,2);H=[];log=[]
    seen={}
    def put(a,b):
        nonlocal best,maxz
        l,h,k,f=bound(a)
        if l>best:best=l;maxz=a
        upper=min(h*(b/a)**3,b/128,F(5,768)/a)
        seen[a]=(l,h,k,f)
        heapq.heappush(H,(-upper,a,b))
    for i in range(len(Z)-1):put(Z[i],Z[i+1])
    i=0
    while True:
        high=-H[0][0]
        if i%100==0:print(i,float(maxz),float(best),float(high),flush=True)
        if high<=(1+tol)*best or i>=18000:
            if i>=18000:break
            # Also localize *every* maximizing z. Some older, coarse upper bounds
            # survive below the global tolerance, so tighten the outlying boxes.
            far=[(j,r) for j,r in enumerate(H) if -r[0]>=best and max(abs(r[2]-maxz),abs(r[1]-maxz))>F(1,500)]
            if not far:break
            j,(_,a,b)=max(far,key=lambda q:q[1][2]-q[1][1])
            H.pop(j);heapq.heapify(H)
            m=(a+b)/2;put(a,m);put(m,b);i+=1
            continue
        _,a,b=heapq.heappop(H)
        m=(a+b)/2
        put(a,m);put(m,b)
        i+=1
    live=[(a,b) for ub,a,b in H if -ub>=best]
    aa=min(a for a,b in live);bb=max(b for a,b in live)
    beta=norm.isf(.10)**2/2
    def both(f):return dict(exact=str(f),decimal=float(f))
    out=dict(evals=len(seen),best_z=both(maxz),peak_lower=both(best),peak_upper=both(high),
             z_min=both(aa),z_max=both(bb),width=both(high/best-1),cov_best=1/1024,
             cost_at_10=[beta/float(high),beta/float(best)],costA=1024*beta,
             target=bool(high/best-1<F(5,10000) and bb-aa<F(4,100)))
    dump('peak',out)
    save('boxes',[dict(a=str(a),b=str(b),upper=float(-ub),can_max=int(-ub>=best)) for ub,a,b in sorted(H)])
    save('mesh',[dict(z=float(z),low=float(l),high=float(h),K=k,mass_lost=float(d)) for z,(l,h,k,d) in sorted(seen.items())])
    return out
if __name__=='__main__':
    print(search())
    t=[]
    for a in [F(1,20),F(1,10),F(1,4),F(1,2),F(1),F(2),F(3)]:
        lo,hi,k,d=bound(a)
        t.append(dict(z=float(a),C=float(lo),Cmax=float(hi),projected=float(a/(256*(1+4*a*a))),max_count=k,deficit=float(d)))
    save('constants',t);print(t)
