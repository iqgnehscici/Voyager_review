"""T19. Projection, exact endpoint laws, Gaussian limit and common scoring tools.
K counts source rows (columns of K) in destination columns (rows of K)."""
import itertools as it
from math import pi,sqrt,log,exp
from pathlib import Path
import numpy as np
from scipy.special import gammaln, logsumexp, gammainc, ndtr
from scipy.stats import norm
import csv, json
OUT=Path('results/channels')
Q0=1/sqrt(3)
QS=(.2,Q0,.8)
GS=(0.,.25,.5,.75,1.)
H=np.arange(3)
A=np.array([(s+H)%3 for s in H]+[(s-H)%3 for s in H])
D=np.eye(3,dtype=np.int64)[A].transpose((0,2,1))
def write(name,a):
    OUT.mkdir(exist_ok=True,parents=True)
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(a[0]),lineterminator='\n')
        w.writeheader();w.writerows(a)
def report(name,d):
    OUT.mkdir(exist_ok=True,parents=True)
    (OUT/name).write_text(json.dumps(d,indent=1,default=lambda x:x.item())+'\n')
    print(d,flush=True)
def law(q,g,s=0):
    h=q**(2*(1-g))
    a=np.array([1-2*q+h]*3+[1-h]*3,dtype=float)
    a[s%3]+=6*q
    return a/6
def params(q,g):
    h=q**(2*(1-g))
    return 1.5*(1-q*q),(h-q*q)/(1-q*q) if q<1 else g
def tv(r):
    r=abs(r)
    if r>=1-1e-14:return 1.
    if r<1e-12:return r/2
    return .5*r*(1+r)*(1-r*r)**((1-r)/r)
def isotv(a,d=4,mu=1):
    b=a/mu
    if abs(1-b)<1e-10:return 0.
    if b<1e-15:return 1.
    z=.5*d*log(b)/(b-1)
    return abs(gammainc(d/2,z*b)-gammainc(d/2,z))
def tie(n,q):
    p=(1-q*q)/6
    if p==0:return 1.
    j=np.arange(n//3+1,dtype=float)
    return float(np.exp(logsumexp(gammaln(n+1)-gammaln(n-3*j+1)-3*gammaln(j+1)+3*j*log(p)+(n-3*j)*log(1-3*p))))
def powers(K,n,eta=1.):
    f=K.reshape((-1,9)).astype(float)@D.reshape((6,9)).T
    z=f.reshape((-1,2,3)); z-=z.mean(2,keepdims=True)
    return (z*z).sum(axis=2)/(n*eta) # sums, not averages within each 2D sector
def rule(F,r):
    if abs(r)<1e-14:return np.full(len(F),.5)
    u,v=(F.T if r>0 else F.T[::-1])
    if abs(r)>1-1e-14:return (v<1e-10).astype(float)
    x=abs(r);h=(1-x)/(1+x)*u-2*(1-x)*np.log1p(-x*x)/x
    return (v<h).astype(float)
def binary(K,n):
    return (K[:,:,0].astype(float)-n/3)**2 @np.ones(3)*(9/(4*n))
def eber(x,ax=0):
    return x.std(axis=ax,ddof=1)/sqrt(x.shape[ax])
def batch_counts(m,n,q,g,rng):
    c=sum(rng.multinomial(n//3,law(q,g,s),size=m) for s in H)
    return (c@D.reshape((6,9))).reshape((-1,3,3))
if __name__=='__main__':
    out=[]
    for q in QS:
        for n in [3*2**i for i in range(17)]:
            p=tie(n,q)/2;z=sqrt(3)/(2*pi*(1-q*q))
            out.append(dict(q=q,n=n,N=3*n,error=p,asymptotic=z/n,nPe=n*p,relative=abs(n*p/z-1)))
    write('tie.csv',out)
    print([x for x in out if x['n']==196608])
