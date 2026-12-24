"""T46. The first bridge derivative. Small exact combinatorial checks precede radial summation."""
from itertools import combinations
from pathlib import Path
import csv, json, math, sys
import numpy as np
from scipy.stats import poisson, binom
from scipy.special import roots_legendre
from scipy.linalg import expm
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'/'front'
def tablecheck():
    n=0
    for m in range(1,9):
        for b in range(m+1):
            initial=np.array([0]+[1]*b+[2]*(m-b))
            for a in range(m+1):
                for dest in combinations([x for x in range(m+1) if x!=a],b):
                    f=np.full(m+1,2);f[a]=0
                    if b:f[list(dest)]=1
                    K=np.bincount(3*initial+f,minlength=9).reshape(3,3)
                    D=np.bincount(initial,minlength=3)-np.diag(K)
                    T,H=D[1]-D[2],K[0,1]-K[1,0]
                    assert T*T+H*H==int(a!=0)
                    assert H*H==int(initial[a]!=f[0])
                    n+=1
    return n
def edges(kind,d):
    k=d if kind=='cube' else 4*d
    if kind=='cube':
        m=int(d*(1-math.exp(-1))/2)
        return np.arange(d,0,-1)/d,np.arange(1,d+1)/d,d,m
    u=np.full(k,2./3);v=np.full(k,1./3)
    return u,v,3*d,d//2
def radial(kind,d):
    u,v,lmb,m=edges(kind,d)
    selfloop=1-np.r_[u,0.]-np.r_[0.,v]
    assert selfloop.min()>-1.e-14
    selfloop=np.maximum(selfloop,0.)
    J=int(poisson.ppf(1-1.e-14,lmb))+2
    tail=float(poisson.sf(J,lmb))
    assert tail<1e-13
    p=np.zeros(len(u)+1);p[0]=1.
    b=[];err=0.
    for j in range(J+1):
        b.append(p[:m+1].sum())
        w=p*selfloop
        w[:-1]+=v*p[1:]
        w[1:]+=u*p[:-1]
        p=w
        err=max(err,abs(1-p.sum()))
    assert err<1e-10
    a=np.array(b)
    hit=(np.convolve(a,a)[:J+1]+np.convolve(1-a,1-a)[:J+1])/(np.arange(J+1)+1)
    w=poisson.pmf(np.arange(J+1),lmb)
    normerr=abs(w.sum()+tail-1)
    assert normerr<1e-9
    return float(w@hit),J,tail,float(normerr),float(err)
def direct(kind,d):
    u,v,lmb,m=edges(kind,d)
    R=np.diag(u,1)+np.diag(v,-1)
    G=lmb*(R-np.diag(R.sum(1)))
    def prob(t):return expm(G*t)[0,:m+1].sum()
    def val(t):
        x,y=prob(t),prob(1-t)
        return x*y+(1-x)*(1-y)
    return quad(val,0,1,epsabs=1e-12,epsrel=1e-12)[0]
def cube(d,order):
    u,w=roots_legendre(order)
    scale=1./math.sqrt(d)
    m=int(d*(1-math.exp(-1))/2)
    def prob(t):return binom.cdf(m,d,-np.expm1(-2*t)*.5)
    grid=sorted({min(.5,t*scale) for t in (0,1,4,10,30)}|{.5})
    r=0.
    for a,b in zip(grid,grid[1:]):
        t=.5*((b-a)*u+(a+b))
        p,q=prob(.5-t),prob(.5+t)
        r+=(b-a)*(w@(p*q+(1-p)*(1-q)))
    return float(r)
def checks():
    z={'tables':tablecheck()}
    for d in [4,16]:
        for kind in ['tree','cube']:
            exact=direct(kind,d)
            z[f'{kind}_{d}']=abs(exact-radial(kind,d)[0])
            assert z[f'{kind}_{d}']<1.e-9
            if kind=='cube':
                z[f'bin_{d}']=abs(exact-cube(d,64))
                assert z[f'bin_{d}']<1.e-9
    return z
def run():
    check=checks();rows=[]
    p=(1-math.exp(-1))/2
    for kind,N,asym in [('cube',9,2*math.e*math.sqrt(p*(1-p)/math.pi)),('tree',5,2*math.sqrt(1.5/math.pi))]:
        for j in range(1,N+1):
            d=4**j
            if kind=='cube':
                r=cube(d,128);e=abs(r-cube(d,64));assert e<1.e-7
                info=dict(repeat=e)
            else:
                r,jmax,tail,nerr,derr=radial(kind,d)
                info=dict(truncate=jmax,poisson_tail=tail,pmf_defect=nerr,discrete_defect=derr)
            rho=1./d;one=rho*math.exp(-rho);anyevent=-math.expm1(-rho)
            multi=anyevent-one
            # H has zero mean by symmetry. T has mean in [-anyevent, anyevent].
            lo=one*(1-r)/(one*r+multi)
            hi=(one*(1-r)+multi)/(one*r-anyevent**2) if one*r>anyevent**2 else None
            row=dict(kind=kind,d=d,match=r,scaled=r*math.sqrt(d),limit=asym,
                     small_rate_ratio=(1-r)/r,bridge=rho,lower=lo,upper=hi,**info)
            rows.append(row)
            print(kind,d,r,row['scaled'],asym,lo,hi)
    OUT.mkdir(parents=True,exist_ok=True)
    with (OUT/'front.csv').open('w') as f:
        w=csv.DictWriter(f,dict.fromkeys(x for r in rows for x in r),lineterminator='\n')
        w.writeheader();w.writerows(rows)
    (OUT/'audit.json').write_text(json.dumps(check,indent=1)+'\n')
if __name__=='__main__':
    if '--test' in sys.argv:print(tablecheck())
    else:run()
