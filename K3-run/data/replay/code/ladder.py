"""Deterministic verification of the connected-ladder construction.
No molecular input and no fitted parameters. Exact congruences use rational
polynomials on primitive 2M-th roots. Large n vertical-only statistics use
binomial convolution and are checked against integer arithmetic on a small case.
"""
from pathlib import Path
from functools import lru_cache
import numpy as np
import sympy as sp
import math,json,csv
from scipy.stats import binom
from scipy.signal import fftconvolve
from fractions import Fraction
from itertools import product
out=Path('results/ladder');out.mkdir(parents=True,exist_ok=True)
def exact(M):
    from sympy import Poly,QQ,cyclotomic_poly
    z=sp.symbols('z')
    cyc=Poly(cyclotomic_poly(2*M,z),z,domain=QQ)
    # b_j scaled by 16 at z=exp(i pi/M)
    val=[Poly(12-z**j-z**((2*M-j)%(2*M)),z,domain=QQ).rem(cyc) for j in range(M+1)]
    p=[[Poly(1,z,domain=QQ)] for j in range(M+1)]
    for j in range(M+1):
        for u in range(M):p[j].append((p[j][-1]*val[j]).rem(cyc))
    def diff(a,b):
        return sum((-1)**j*(p[j][a]*p[j+1][b]-p[j][b]*p[j+1][a]) for j in range(M)).rem(cyc)
    num=0
    for h in range(M):
        for a in range(h+1):
            assert diff(a,h-a).is_zero
            num+=1
    lead=diff(M,0)
    assert lead==Poly((-1)**M*4*M,z,domain=QQ)
    return dict(M=M,rank=M-1,identical=num,first_gap=str(Fraction(int(lead.LC()),2*M*16**M)))
def levels(M):
    b=.75-.125*np.cos(np.pi*np.arange(M+1)/M)
    ords=[(j,j+1) if j%2==0 else (j+1,j) for j in range(M)]
    mix=[x for p in ords for x in (p,p[::-1])]
    assert np.all(np.diff(b[np.array(ords)],axis=0)>=0)
    return b,[ords,mix]
def distribution(M,n):
    b,both=levels(M)
    a=binom.pmf(np.arange(n+1),n,b[:,None])
    a/=a.sum(1)[:,None]
    @lru_cache(None)
    def total(i,j):
        p=fftconvolve(a[i],a[j]);return np.maximum(p,0.)
    @lru_cache(None)
    def tail(i,j):
        # P(B_i-B_j>=u), u=1..n.
        dif=fftconvolve(a[i],a[j,::-1])
        return np.cumsum(np.maximum(dif[-1:n:-1],0))[::-1]
    ans=[]
    for law in both:
        pmf=sum(total(i,j) for i,j in law)/len(law)
        assert abs(pmf.sum()-1)<1.e-10
        mean=np.array([b[list(q)] for q in law]).mean(0)
        es=2*n*np.sum(mean*(1-mean))
        chi=np.sum(pmf*(np.arange(2*n+1)-1.5*n)**2)/(2*n)
        W=np.zeros(n)
        for (i,j),(k,l) in product(law,repeat=2):
            W+=tail(i,k)*tail(l,j)+tail(k,i)*tail(j,l)
        ed=W@(2*np.arange(n)+1)/len(law)**2
        ans.append([pmf,chi,ed/es,ed,es])
    err=abs(ans[0][0]-ans[1][0]).sum()
    d0=ans[0][2];d1=ans[1][2]
    assert err<1.e-10 and d0<1+1.e-8
    assert abs(ans[0][1]-ans[1][1])<1.e-10
    vp=(b[:-1]*(1-b[:-1])+b[1:]*(1-b[1:]))
    bound=(np.maximum(np.sqrt(n)*np.diff(b)-np.sqrt(2*vp),0)**2).sum()/(2*M*M*.75)
    assert d1+1.e-7>=bound
    return dict(M=M,n=n,chi=ans[0][1],ordered=d0,unordered=d1,ED_ordered=ans[0][3],ED_unordered=ans[1][3],ES=ans[0][4],lower_X=bound,L1_hist=err)
def small(n=6):
    # M=3 rational levels, brute-force joint distribution of both cell counts.
    b=[10,11,13,14]
    def laws(p):return [math.comb(n,k)*p**k*(16-p)**(n-k) for k in range(n+1)]
    P=[laws(p) for p in b]
    ref=distribution(3,n)
    exact=[]
    for i,cases in enumerate(levels(3)[1]):
        tab={(k,l):sum(P[a][k]*P[b][l] for a,b in cases) for k,l in product(range(n+1),repeat=2)}
        assert sum(tab.values())==len(cases)*16**(2*n)
        q=sum(va*vb*min((a-c)**2,(b-d)**2) for (a,b),va in tab.items() for (c,d),vb in tab.items() if (a-c)*(b-d)<0)
        v=Fraction(q,sum(tab.values())**2)
        assert abs(float(v)-ref[['ED_ordered','ED_unordered'][i]])<1.e-11
        exact.append(str(v))
    return dict(M=3,n=n,ED=exact)
def ladder_lower(M,n,t=.1):
    b,law=levels(M)
    d=np.exp(-2*t*(1-np.cos(np.pi*np.arange(2*n)/n))).mean()
    # Var R for one cell <= n[dp(1-dp)+p²(1-d)] since both returns from rungs
    # are necessary for a mutual hit and a horizontal non-return is necessary.
    v=(d*b)*(1-d*b)+b*b*(1-d)
    B=np.maximum(0,np.sqrt(n)*d*np.diff(b)-np.sqrt(2*(v[:-1]+v[1:])))
    mean=.75*d
    lower=np.sum(B**2)/(2*M**2*4*mean*(1-mean))
    # Conditional h_i = Bernoulli p_i times horizontal fixed-point Bernoulli.
    # For the latter, off-diagonal abs row sum <= 1-d via CS on transfers.
    cap=1+(7/8)*(1-d)/(d*(1-d*7/8))
    return dict(M=M,n=n,t=t,diagonal=d,lower_X=lower,upper_O=cap)
def save(fn,rows):
    with (out/(fn+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def main():
    exacts=[exact(M) for M in range(2,19)]
    save('moments',exacts)
    a=small();print(a)
    (out/'small.json').write_text(json.dumps(a,indent=2)+'\n')
    par=[(M,2**k) for M in (2,3,4,6,8,12) for k in range(4,15)]
    table=[];bound=[]
    for M,n in par:
        r=distribution(M,n);t=ladder_lower(M,n)
        if M==3 and n in [256,2048,8192,16384]:print(r,t)
        table.append(r);bound.append(t)
    save('vertical',table)
    save('connected',bound)
    print('Exact moments:',sum(e['identical'] for e in exacts),'vertical maximal TV',max(x['L1_hist'] for x in table)/2)
if __name__=='__main__':main()

