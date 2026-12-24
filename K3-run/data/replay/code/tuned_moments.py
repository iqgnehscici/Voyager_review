"""T26. Exact fifth moments via multivariate Newton interpolation on 126 feasible tables.
All moment comparisons are signed (turn-substituted pulse minus ordinary swaps).
No spectral decomposition or fitted probability is used. The symbol rho is NOT g/w.
"""
import csv, math, json
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod, comb, factorial as fac, sqrt
from pathlib import Path
from restore_exact import rows
from tricolor import D

BASE=Path('results/tuned')
R=5
terms=[t for t in product(range(R+1),repeat=4) if sum(t)<=R]
terms.sort(key=lambda x:(sum(x),x))
K=len(terms)
idx={t:j for j,t in enumerate(terms)}
null=[0]*K
def fall(x,d):return prod(x-i for i in range(d))
def generalized(x,d):return fall(x,d)//fac(d)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def mon(q,x):return prod(generalized(a,b) for a,b in zip(x,q))
# Multi-index multiplication and expansion of products of (t-1)^a
sums=[[(i,idx[tuple(x-y for x,y in zip(t,u))]) for i,u in enumerate(terms)
        if all(a>=b for a,b in zip(t,u))] for t in terms]
shift=[[(i,(-1)**(sum(u)-sum(t))*mon(t,u)) for i,u in enumerate(terms)
        if mon(t,u)] for t in terms]
def mult(a,b):return [sum(a[x]*b[y] for x,y in pairs) for pairs in sums]
def scalar(a,b):return sum(i*j for i,j in zip(a,b))
def newton(c):return [sum(w*c[i] for i,w in v) for v in shift]
def matmul(A,x):return [scalar(v,x) for v in A]
def qmul(p,q):
    a,b=p
    c,d=q
    x,y,u,v=mult(a,c),mult(b,d),mult(a,d),mult(b,c)
    return ([r+3*s for r,s in zip(x,y)],[r+s for r,s in zip(u,v)])
def tile(n,h): # rho=h/2. n/3 offsets. numerator on common denominator 18^5.
    one=null.copy();one[0]=1
    z=(one,null)
    base=[list(map(int,t)) for t in D[:,:2,:2].reshape((6,4)).tolist()]
    for s in range(3):
        # At q*=1/sqrt3, rotation excess parameter h/2
        # rotations: (4+h+[4 or -2]sqrt3)/18; flips (2-h)/18.
        p=[[w+h if j<3 else 2-h for j,w in enumerate([4]*6)],
           [4 if j==s else -2 if j<3 else 0 for j in range(6)]]
        a,b=([scalar(ws,[mon(u,t) for t in base]) for u in terms] for ws in p)
        assert a[0]==18 and b[0]==0
        a[0]=0
        x=(one,null)
        c,d=null.copy(),null.copy()
        for j in range(R+1):
            w=comb(n//3,j)*18**(R-j)
            c=[i+w*k for i,k in zip(c,x[0])]
            d=[i+w*k for i,k in zip(d,x[1])]
            x=qmul(x,(a,b))
        z=qmul(z,(c,d))
    # Convert binomial moments to those of the four centered free counts.
    inv=[mon(t,[-n//3]*4) for t in terms]
    return tuple(newton(mult(a,inv)) for a in z),18**(3*R)
def margin(n,s):
    T=n//3
    p=(T+4*s,T-2*s,T-2*s)
    r=(T-2*s,T+s,T+s)
    return p,r,r
def cond(n,L,den):
    # Inputs and outputs have free coordinates in column order within each row.
    const=[fall(L[0],a+b)*fall(L[1],c+d)*(den//(fall(n,a+b+c+d)*fac(a)*fac(b)*fac(c)*fac(d)))
           for a,b,c,d in terms]
    def cov(x,y):
        xx=[fall(x,i) for i in range(R+1)]
        yy=[fall(y,i) for i in range(R+1)]
        return [w*xx[a+c]*yy[b+d] for w,(a,b,c,d) in zip(const,terms)]
    return lru_cache(None)(cov)
def transform(n,s):
    den=fall(n,R)*fac(R)
    m=margin(n,s)
    laws=[cond(n,v,den) for v in m]
    def output(t):
        r=rows(tuple(x+n//3 for x in t),n)
        # Entries at some interpolation nodes can be negative for n<15. The falling polynomials still interpolate.
        assert n>=R and (n<15 or min(map(min,r))>=0)
        a,b,c=(l(x,y) for l,(x,y,z) in zip(laws,r))
        return mult(mult(a,b),c)
    return list(zip(*map(output,terms))), den**3
def eq_bc(n):
    # Raw factorial moments of a uniform permutation table
    return [F(fall(n,a+b)*fall(n,c+d)*fall(n,a+c)*fall(n,b+d),
              fall(3*n,sum(t))*prod(map(fac,t))) for t in terms for a,b,c,d in [t]]
def uniform_weights(n):
    eq=eq_bc(n)
    den=math.lcm(*(v.denominator for v in eq))
    ctr=mult([int(x*den) for x in eq],[mon(t,[-n//3]*4) for t in terms])
    return newton(ctr),den
def testpol(t,n):
    a,b,c,d=t
    i=3*a-n
    j=a+2*b-n
    k=a+2*c-n
    l=a+2*b+2*c+4*d-3*n
    det=i*l-3*j*k
    return 9*det*det,9*det*((i*i-3*j*j)*l+6*i*j*k),9*det*(9*k*k-l*l)*l
def moments(n,s,arms,swaps):
    coeff,den=transform(n,s)
    uniform,ud=uniform_weights(n)
    assert [F(x,den*ud) for x in matmul(coeff,uniform)]==eq_bc(n)
    out=[]
    def transport(wa):
        # Projections include the shifted integer origins of the actual terminal counts.
        m=matmul(coeff,wa)
        assert all(u==0 for u,t in zip(m,terms) if sum(t)<=3)
        c=newton(m)
        return tuple(scalar(c,g) for g in zip(*(testpol(t,n) for t in terms))),m
    for h,arm in arms:
        (x,r),d=arm,den*18**(3*R)
        a0,_=transport([v-w for v,w in zip(x,swaps[0])])
        a1,_=transport([v-w for v,w in zip(r,swaps[1])])
        alpha,beta=(F(g,d*16*n*n) for g in [a0[0],a1[0]])
        assert beta==0
        rho=F(h,2)
        y0=F(6*s,n)
        k=(F(2,9)-(2*n-1)*y0**2/6-(n-F(2,3))*y0**3/6)/(n-1)**2
        assert alpha==k*6*(rho**2+(rho-rho**2)/n)
        amp=F(a0[1],d*32*n*n)
        extra=F(a1[1],d*32*n*n)
        proj=(float(amp)+sqrt(3)*float(extra))*sqrt(3/n)
        amp2=F(a0[2],d*32*n*n)
        extra2=F(a1[2],d*32*n*n)
        proj2=(float(amp2)+sqrt(3)*float(extra2))*sqrt(3/n)
        out.append(dict(n=n,move=s,rho=float(rho),kappa=str(k),quartic=str(alpha),
                    fifth_rational=str(amp),fifth_sqrt3=str(extra),fifth=proj,
                    fifth_n3=n**3*proj/float(rho*rho),J1=n**3*proj,J2=n**3*proj2,
                    second_rational=str(amp2),second_sqrt3=str(extra2)))
    return out
def generate():
    for m in (1,2,4,8,16,32,64,128,256):
        for a,b in ((3,0),(0,0),(3,3),(3,-3)):
            n=54*m*m+a*m+b
            raw={h:tile(n,h)[0] for h in (0,1,2)}
            arms=[(h,raw[h]) for h in (2,1)]
            for move in (m,0):
                for y in moments(n,move,arms,raw[0]):
                    u=float(F(y['quartic']))/y['rho']**2
                    uf=u*(n**(2 if move==0 else 2.5 if a==0 else 3))
                    t=4/3 if move==0 else -2*sqrt(6)/9 if a==0 else 4*(3*b+2)/9
                    y.update(m=m,a=a,b=b,scaled=uf,target=t,err4=abs(uf/t-1),
                             err5=abs(y['fifth_n3']/(40*sqrt(2)/9)-1) if move else '',
                             share4=1/(1+12/40*(y['fifth_n3']/(u*n**3))**2))
                    yield y
        print('finished',m,flush=True)
def main():
    BASE.mkdir(exist_ok=True,parents=True)
    out=list(generate())
    with (BASE/'moments.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]),lineterminator='\n')
        w.writeheader();w.writerows(out)
    last=[x for x in out if x['m']==256]
    a=max(x['err4'] for x in last)
    b=max(x['err5'] for x in last if x['move'])
    c=max(abs(x['share4']-1/16) for x in last if x['move'] and x['a']==3 and not x['b'])
    report=dict(count=len(out),max4=a,max5=b,err_share=c,pass_4=a<.02,pass_5=b<.02,
             pass_share=c<.005,note='The two n=54 specifications coincide at m=1.')
    print(report)
    (BASE/'moments.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__': main()

