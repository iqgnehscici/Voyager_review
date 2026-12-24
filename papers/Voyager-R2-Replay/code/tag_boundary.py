"""Theory-only checks for the growing resolution theorem.
No simulated trajectories. All half-step cancellations use exact cyclotomic
polynomial arithmetic. Floating curves illustrate proved inequalities only.
"""
from pathlib import Path
from math import pi, sqrt
import numpy as np
import sympy as sp
import csv, json
from functools import lru_cache
from fractions import Fraction as Rat
from scipy.optimize import brentq
from ladder import save
dest=Path('results/ladder');dest.mkdir(parents=True,exist_ok=True)

def cert(r):
    m,L=2*r+1,r//2+1
    first=m-2*(L-1)
    z=sp.symbols('z')
    mod=sp.Poly(sp.cyclotomic_poly(2*m,z),z,domain=sp.QQ)
    def red(p):
        return sp.Poly(p,z,domain=sp.QQ).rem(mod)
    cr=[red(z**a) for a in range(2*m)]
    B=[12-cr[j]-cr[-j] for j in range(m+1)]
    # B[j] is 16 b_j. W[j] is m L w_j.
    W=[L+sum(((L-h)*(-1)**h*(cr[(h*(2*j+1))%(2*m)]+cr[(-h*(2*j+1))%(2*m)]) for h in range(1,L)),red(0))
        for j in range(m)]
    assert sum(W)==red(m*L) and W[r]==red(L**2) and W==W[::-1]
    assert sum((W[j]*(B[j]+B[j+1]) for j in range(m))).rem(mod)==red(24*m*L)
    @lru_cache(None)
    def Pow(j,a):
        return red(1) if not a else (B[j]*Pow(j,a-1)).rem(mod)
    def diff(h,a):
        return sum(((-1)**j*W[j]*(Pow(j,a)*Pow(j+1,h-a)-Pow(j,h-a)*Pow(j+1,a)) for j in range(m))).rem(mod)
    num=after=0
    for h in range(first):
        for a in range(h+1):
            assert diff(h,a).is_zero
            if h<=r:num+=1
            else:after+=1
    lead=diff(first,first)
    assert not lead.is_zero
    return dict(r=r,levels=m,window=L,central=str(Rat(L,m)),identity_tests=num,
                extra_zeros=after,first_nonzero=first,scaled_polynomial=str(lead.as_expr()))
def trig(r):
    m=2*r+1;L=r//2+1
    theta=pi*(np.arange(m)+0.5)/m
    w=L/m*(np.sinc(L*(theta/pi-0.5))/np.sinc(theta/pi-0.5))**2
    gap=.25*np.sin(pi/(2*m))*np.sin(theta)
    assert abs(w.sum()-1)<1.e-11 and w.min()>=0 and w[r]>=.25
    return w,gap
def band(r,n):
    m=2*r+1
    w,gap=trig(r)
    d=2/3
    # This upper bound on the conditional correlation norm uses the
    # factorized horizontal covariance estimate in the companion proof.
    cap=1+.875*(1-d)/(d*(1-d*.875))
    a=sqrt(.5*n*d*d*float((w*w)@(gap*gap))) # sqrt E D(means)/s for X
    b=max(0.,a-sqrt(cap))
    e=2/(pi*(2*(r//4)+1))
    upper=2*2*n*e/sqrt(n)
    assert max(0.,b-sqrt(cap))<=upper+1.e-8 and a>=d*sqrt(n)/(16*sqrt(2)*m)-1.e-8
    return dict(r=r,n=n,k=2*n,M=m,central_mass=w[r],central_gap=gap[r],collision=.5*float(w@w),
        X_noiseless_root=a,O_root_upper=sqrt(cap),X_root_lower=b,X_root_upper=a+sqrt(cap),
        root_gap_lower=max(0.,b-sqrt(cap)),root_gap_upper=upper,cheb_tail=e)
def examples():
    # brute force check of f and the polynomial reconstruction error
    err=[]
    from numpy.polynomial.chebyshev import chebval
    for r in (1,3,4,7,8,12,16,24,32,64,128):
        J=r//4
        p=np.zeros(2*J+1);p[0]=2/pi
        u=np.arange(1,J+1)
        p[2::2]=4/pi*(-1.)**(u-1)/(4*u*u-1.)
        n1,n2=57,93
        X=np.arange(-n1,n1+1)[:,None]
        Y=np.arange(-n2,n2+1)[None,:]
        truth=np.sqrt(np.minimum(X.clip(0)**2+Y.clip(0)**2,(-X).clip(0)**2+(-Y).clip(0)**2))
        assert np.all(2*truth==abs(X)+abs(Y)-abs(X+Y))
        q=(n1*chebval(X/n1,p)+n2*chebval(Y/n2,p)-(n1+n2)*chebval((X+Y)/(n1+n2),p))/2
        bound=2/(pi*(2*J+1))
        rerr=abs(q-truth).max()/(n1+n2)
        assert rerr<=bound+1.e-12
        err.append(dict(r=r,degree=2*J,error=rerr,bound=bound))
    return err
def main():
    rows=[cert(r) for r in range(1,17)]
    save("envelope_moments",rows)
    grid=[1,2,3,4,6,8,12,16,24,32,48,64,96,128,192,256,384,512,768,1024,1536,2048,3072,4096]
    bands=[band(r,2**j) for r in grid for j in (11,15,19,23,27,31,35) if r<=2**(j+1)]
    save("envelope",bands)
    save("chebyshev",examples())
    def time(n):
        q=2*(1-np.cos(pi*np.arange(2*n)/n))
        return float(brentq(lambda t:np.exp(-t*q).mean()-2/3,0.,1.))
    times={str(n):time(n) for n in (2,3,4,8,64,2048)}
    test=dict(exact_identities=sum(x['identity_tests'] for x in rows),r_max=rows[-1]['r'],
        extra_zeros=sum(x['extra_zeros'] for x in rows),nonzero=len(rows),
        times_at_two_thirds=times,illustrative_bounds=len(bands),integer_pairs=115*187)
    Path("checks/tag_boundary.json").write_text(json.dumps(test,indent=2)+'\n')
    print(test)
if __name__=="__main__":main()

