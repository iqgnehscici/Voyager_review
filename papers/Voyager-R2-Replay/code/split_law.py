"""T36. Johnson distance update at exact half split. No floating FFT.
Compile code/split.cpp at build/split before calling. All risk distances
are single-release Hellinger distances. No tests here use finite-L Pe.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial,prod,isqrt,comb,sqrt
from itertools import chain
from collections import defaultdict
import hashlib,subprocess,tempfile,json
from boundary import OUT,fall,inc,times,certificate,write,by_precision
from restore_exact import D,flow,rows

Q96=1<<96
S=6,12,18,24,36,48,60,72,96,120
a=(sqrt(3)-1)/8
G=10**42
def contrasts(n):
    return [n]+([1,1000*n,6 if n==36 else 10] if n in [36,96] else [])
def tile(k,d):
    # d=0 is the reference; otherwise rho=1/d
    v=max(d,1)
    num=2*bool(d)
    return (4*v+num,4*v) if k==0 else (4*v+num,-2*v) if k==1 else (2*v-num,0)
def direct(n,d,r):
    p={(0,0,0,0):(1,0)}
    for i in range(n):
        q={}
        for j,v in enumerate(D[:,:2,:2].reshape((6,4)).tolist()):
            w=tile(2 if j>=3 else int(j!=i%3),d)
            for t,x in p.items():
                inc(q,tuple(a+b for a,b in zip(t,v)),times(x,w))
        p=q
    z=(18*max(d,1))**n
    assert tuple(map(sum,zip(*p.values())))==(z,0)
    x=n//2+r;y=n-x
    return flow(p,n,((n,0,0),(0,x,y),(0,y,x))),z*factorial(n)**3
def run(n,d,path,uniform=False):
    def floor(k):
        x,y=tile(k,d)
        return (
            x*Q96+(isqrt(3*(Q96*y)**2) if y>=0 else -1-isqrt(3*(Q96*y)**2)))//(18*max(d,1))
    f=path/f'{n}_{d}{int(uniform)}.bin'
    t=path/'input'
    with t.open('w') as out:
        for k in [0,1,2]:
            x,y=tile(k,d)
            val=floor(k)
            assert (x*Q96+(isqrt(3*(Q96*y)**2) if y>=0 else -1-isqrt(3*(Q96*y)**2)))//(18*max(d,1))==val
            print(val>>64,val%(1<<64),file=out)
    c=int(subprocess.check_output(['build/split',str(n),t,f]+(['uniform'] if uniform else [])))
    assert f.stat().st_size==c*48
    return f
def slices(n):
    for a in range(n//3+1):
        for b in range(a,(n-a)//2+1):
            u=len({a,b,n-a-b})
            yield a,b,[0,1,3,6][u]
def coords(n,a,b):
    return [(a,b,c,d) for c in range(n-a+1) for d in range(max(0,n-a-b-c),min(n-b,n-c)+1)]
def load(fp,h,size):
    buf=fp.read(size*48);h.update(buf)
    assert len(buf)==size*48
    return [int.from_bytes(buf[i:i+48],'little') for i in range(0,len(buf),48)]
def station(path):
    n=6;z=comb(n,n//2)**2
    f=run(n,0,path,True)
    with f.open('rb') as inp:
        total=0
        for a,b,m in slices(n):
            ix=coords(n,a,b)
            w=load(inp,hashlib.sha256(),len(ix))
            for t,v in zip(ix,w):
                count=factorial(n)**6//prod(factorial(j) for j in chain.from_iterable(rows(t,n)))
                assert v==z*count
                total+=m*v
        assert not inp.read(1) and total==z*factorial(3*n)
def down(x):
    v=isqrt(x.numerator*G**2//x.denominator)
    return Q(v,G)
def compare(n,d,ref,pulse):
    den=comb(n,n//2)**2*Q96
    pcheck=n==6
    if pcheck:
        u,z=direct(n,0,0);v,j=direct(n,d,0)
        prec=10**136
    h1,h2=hashlib.sha256(),hashlib.sha256()
    U=V=lower=upper=N=count=0
    with ref.open('rb') as f,pulse.open('rb') as g:
        for a0,b0,m in slices(n):
            ix=coords(n,a0,b0)
            N+=m*len(ix);count+=len(ix)
            x=load(f,h1,len(ix));y=load(g,h2,len(ix))
            U+=m*sum(x);V+=m*sum(y)
            lo=hi=0
            for i,jj in zip(x,y):
                r=abs(isqrt(i<<140)-isqrt(jj<<140))
                lo+=max(r-1,0)**2;hi+=(r+1)**2
            lower+=m*lo;upper+=m*hi
            if pcheck:
                for t,i,jj in zip(ix,x,y):
                    for src,tden,val in [(u,z,i),(v,j,jj)]:
                        h=src.get(t,(0,0))
                        lb,ub=by_precision(*h,tden,prec)
                        assert ub*den-val*prec>=0
                        assert ub*den-val*prec<den*10**114
        assert not f.read(1) and not g.read(1)
    assert 0<U<=den and 0<V<=den
    # 8 H^2 = 4 sum (sqrt p - sqrt q)^2. Every sqrt here was floored at 70 bits.
    e=down(Q(4*(den-U),den))+down(Q(4*(den-V),den))+Q(2,G)
    x=down(Q(4*lower,den<<140));y=down(Q(4*upper,den<<140))+Q(1,G)
    l=max(x-e,0)**2;h=(y+e)**2
    assert 0<l<=h
    if pcheck:
        common=z*j
        L,H,k=certificate({t:(x*j,y*j) for t,(x,y) in u.items()},{t:(x*z,y*z) for t,(x,y) in v.items()},common)
        assert l<=Q(L,k)<=Q(H,k)<=h
    pred=(.75/d**4+40*a**2/(n*d**2))/n**2
    return dict(n=n,d=d,cells=N,reps=count,sha0=h1.hexdigest(),sha1=h2.hexdigest(),
                fraction0=str(Q(den-U,den)),fraction1=str(Q(den-V,den)),
                lower=str(l),upper=str(h),lo=float(l),hi=float(h),prediction=pred,
                ratio_low=float(l)/pred,ratio_high=float(h)/pred,direct=pcheck)
def full(n):
    with tempfile.TemporaryDirectory(dir='build') as sub:
        p=Path(sub)
        if n==6:station(p)
        ref=run(n,0,p)
        for d in list(dict.fromkeys(contrasts(n)+([1] if n==6 else []))):
            x=run(n,d,p)
            row=compare(n,d,ref,x)
            print(n,d,row['cells'],row['lo'],row['hi'],row['ratio_low'],row['ratio_high'],flush=True)
            yield row
            x.unlink()
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    data=[]
    for n in S:
        data.extend(full(n));write('split_A.csv',data)
if __name__=='__main__':
    main()

