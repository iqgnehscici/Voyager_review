"""Follow-up to T36. Interpolate in n only. Keep formal q and h=E[sign].
Six old-row factorial marks for the first two colors. No numerical data used.
"""
from collections import defaultdict
from functools import lru_cache
from math import prod, factorial as fac, comb, lcm
from itertools import product
from fractions import Fraction as F
from pathlib import Path
from tuned_moments import terms,testpol,fall,shift
from boundary import write,OUT

N=5
STEP=8**6
# P maps packed exponents in 6 site variables and (q,h) to integer coefficient
def degree(code):
    return sum((code>>i)&7 for i in range(0,18,3))
def mul(A,B):
    out=defaultdict(int)
    groups=[[p for p in B.items() if degree(p[0])<=u] for u in range(6)]
    for code,a in A.items():
        for t,b in groups[5-degree(code)]:out[code+t]+=a*b
    return {k:v for k,v in out.items() if v}
def one(s):
    p=defaultdict(int)
    for j in range(6):
        u=8**(2*(j%3))
        v=8**(2*((j+(1 if j<3 else -1))%3)+1)
        for t in (0,u,v,u+v):
            p[t]+=1
            p[t+STEP]+=(6*(j==s)-2 if j<3 else 0)
            p[t+8*STEP]+=1 if j<3 else -1
    return {k:v for k,v in p.items() if v}
@lru_cache(None)
def power():
    g=mul(mul(one(0),one(1)),one(2))
    assert g.pop(0)==216
    assert all(degree(k)>0 for k in g)
    p=[{0:1}]
    for r in range(N):p.append(mul(p[-1],g))
    return p
def init(n):
    f=defaultdict(lambda:defaultdict(int))
    for r,v in enumerate(power()):
        w=comb(n//3,r)*216**(5-r)
        for key,value in v.items():
            j,a=divmod(key,STEP)
            f[a][j]+=value*w
    return f
def theo(n):
    # Coefficients of n^(3/2) E[J_i]/sqrt(3), as polynomials in q and h
    c=init(n);d=fall(n,N)
    X=[defaultdict(int),defaultdict(int)]
    polys=[[sum(w*z[i] for i,v in enumerate(shift) for jj,w in v if jj==j) for j in range(len(terms))] for z in list(zip(*(testpol(t,n) for t in terms)))[1:]]
    for j,(a,b,r,s) in enumerate(terms):
        vals=[y[j] for y in polys]
        if not any(vals):continue
        for r1,s1 in product(range(r+1),range(s+1)):
            # coefficient of binom(c,r)binom(d,s) after splitting independently
            I=r1+s1;J=r+s-I
            w=fall(n//2,I)*(d//fall(n,I))*fall(n//2,J)*(d//fall(n,J))
            t=a+8*b+64*(r1+8*s1)+4096*(r-r1+8*(s-s1))
            for key,v in c[t].items():
                for y,val in zip(X,vals):y[key]+=val*w*v
    den=216**5*d*d*32*n
    return [{(key%8,key//8):F(value,den) for key,value in y.items() if value} for y in X]
def adjusted(poly):
    # substitute h=q^2+t; report the polynomial in q,t
    g=defaultdict(F)
    for (i,j),v in poly.items():
        for s in range(j+1):g[i+2*(j-s),s]+=v*comb(j,s)
    return {k:v for k,v in sorted(g.items()) if v}
def prep(n):
    x,y=theo(n)
    z={k:x.get(k,0)+y.get(k,0) for k in x.keys()|y.keys()}
    return list(map(adjusted,(x,y,z)))
def check(n):
    # These predictions followed the exact calculation at n=6,12,18.
    h=F(45*(n-3),2*(n-1))
    a={(2,1):h,(3,1):-h,(0,2):F(-45,4)}
    b={(2,1):F(45*(2*n-3),2*(n-1)**2),(3,1):-h/(n-1),(0,2):F(45,4)}
    c={(2,1):F(45*n*(n-2),2*(n-1)**2),(3,1):-h*n/(n-1)}
    for j,(obj,target) in enumerate(zip(prep(n),(a,b,c)),1):
        t={k:v for k,v in obj.items() if k[1]}
        assert t==target,(n,j,t,target)
        assert all(s!=1 for s,r in obj)
        for (u,v),e in obj.items():yield dict(n=n,J=['J1','J2','sum'][j-1],q=u,delta=v,rat=str(e))
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    cert=[x for n in range(6,97,6) for x in check(n)]
    write('split_identity.csv',cert)
    print(16,'formal polynomial checks at n=6,12,...,96 on a degree <=15 identity')
if __name__=='__main__':main()

