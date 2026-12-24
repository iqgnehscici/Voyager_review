"""Exact polynomial certificates for protocol 42. No molecular files read in --test."""
import math, functools, sys
from fractions import Fraction as F
from rank_analysis import passed,dec,BETS
import numpy as np
def polymul(a,b):
    out=[0]*(len(a)+len(b)-1)
    for j,z in enumerate(a):
        if z:
            for i,w in enumerate(b):out[j+i]+=z*w
    return out
class Curve:
    """Nonnegative power coefficients. Lower in 1/u, upper in u."""
    def __init__(self,data,side):
        U,D,B,cap=data
        assert side in ('lower','upper') and type(B)==type(cap)==int
        self.side=side
        n,l,m=U.shape
        assert D.shape==U.shape and 0<=U.min()<=U.max()<=cap and 0<=D.min()<=D.max()<=B
        bank=list(zip(U.tolist(),D.tolist()))
        f=20*(B if side=='lower' else cap)
        p=[0]*(n*m+1)
        for b in BETS:
            whole=[1]
            for x,y in bank:
                avg=[0]*(m+1)
                for s,t in zip(x,y):
                    q=[1]
                    for a,d in zip(s,t):
                        assert type(a)==type(d)==int
                        q=polymul(q,[f-b*d,b*a] if side=='lower' else [f-b*a,b*d])
                    avg=[i+j for i,j in zip(avg,q)]
                whole=polymul(whole,avg)
            p=[i+j for i,j in zip(p,whole)]
        assert all(type(x)==int and x>=0 for x in p)
        den=len(BETS)*(l*f**m)**n
        t=math.gcd(den,*p)
        self.p=tuple(x//t for x in p)
        self.den=den//t
    @functools.lru_cache(None)
    def val(self,u):
        if u is None:
            assert self.side=='lower'
            return (self.p[0],self.den)
        u=F(u)
        assert u>=0
        if self.side=='lower':
            assert u>0
            u=1/u
        x,y=u.numerator,u.denominator
        z=self.p[-1];q=1
        for a in self.p[-2::-1]:
            q*=y; z=x*z+a*q
        return z,self.den*q
    def invert(self,target,res=10**6):
        def yes(unit):return passed(self.val(F(unit,res)),target)
        low=self.side=='lower'
        i,j=(1 if low else 0),res
        if yes(i)!=low:return dict(bound=False,reason='floor')
        while yes(j)==low and j<10**6*res:i,j=j,j*2
        if yes(j)==low:return dict(bound=False,reason='range')
        while j>i+1:
            z=(i+j)//2
            if yes(z)==low:i=z
            else:j=z
        assert yes(i)==low and yes(j)!=low
        return dict(bound=True,lo=i/res,hi=j/res,e_lo=dec(self.val(F(i,res))),e_hi=dec(self.val(F(j,res))))
def direct(data,side,u):
    """Separate implementation multiplies raw, unreduced integer factors at one u."""
    U,D,B,cap=data
    n,l,m=U.shape
    if side=='lower':
        if u is None:a,b=1,0
        else:a,b=u.numerator,u.denominator
        f=20*B*a;A=b*U-a*D
    else:
        a,b=u.numerator,u.denominator
        f=20*cap*b;A=a*D-b*U
    L=A.tolist()
    z=sum(math.prod(sum(math.prod(f+w*x for x in pair) for pair in start) for start in L) for w in BETS)
    return z,(l*f**m)**n*len(BETS)
def times(x,y):
    return x[0]*y[0],x[1]*y[1]
def equal(x,y):
    return x[0]*y[1]==x[1]*y[0]
def certificate(lo,hi,shift,target,early=False):
    """Rational interval comparison for the continuum infimum. shift is in hundredths."""
    best=None;arg=None;good=True
    def add(a,b,h):
        nonlocal best,arg,good
        q=times(lo.val(None if b is None else F(b+shift,100)),hi.val(F(a,100)))
        if not passed(q,target):good=False
        if best is None or q[0]*best[1]<q[1]*best[0]:best=q;arg=[a,b]
    for i in range(800):
        add(i,i+1,shift)
        if early and not good:return False
    j=800
    for depth in range(33):
        if passed(times(lo.val(None),hi.val(F(j,100))),target):
            add(j,None,shift)
            break
        if depth==32:
            add(j,None,shift)
            assert not good
            break
        add(j,j*2,shift);j*=2
        if early and not good:return False
    if early:return good
    return dict(delta=shift/100,certified=good,lower=dec(best),
        worst_interval=[None if z is None else z/100 for z in arg],doublings=depth)
def gap(lo,hi,target):
    first=certificate(lo,hi,0,target)
    if not first['certified']:return dict(at0=first,bound=False)
    i,j=0,401
    while j>i+1:
        z=(i+j)//2
        if certificate(lo,hi,z,target,True):i=z
        else:j=z
    best=certificate(lo,hi,i,target)
    bad=certificate(lo,hi,j,target) if j<=400 else None
    assert best['certified'] and (bad is None or not bad['certified'])
    return dict(at0=first,bound=True,best=best,next_test=bad)
def test():
    rng=np.random.default_rng(621425)
    for size in ((2,3,2),(16,32,6)):
        U=rng.integers(4,9,size).astype(object);D=rng.integers(1,4,size).astype(object)
        inp=U,D,4,8
        for side in ('lower','upper'):
            r=Curve(inp,side)
            for u in [F(1,7),F(1,2),F(3),F(82277,20000),None if side=='lower' else F(0)]:
                assert equal(direct(inp,side,u),r.val(u))
            if size[0]==2:
                v=F(3,2)
                q=F(0)
                for b in BETS:
                    x=F(1)
                    for u,d in zip(U,D):
                        y=F(0)
                        for a,e in zip(u,d):
                            val=(a/v-e)/4 if side=='lower' else (v*e-a)/8
                            y+=math.prod(1+F(b,20)*t for t in val)
                        x*=y/size[1]
                    q+=x/len(BETS)
                assert F(*r.val(v))==q
    z=np.ones((16,32,6),dtype=object);z[:]=1
    lo=Curve((4*z,z,1,4),'lower');hi=Curve((z,z,1,4),'upper')
    r=gap(lo,hi,160)
    assert r['bound'] and 2.4<r['best']['delta']<3.
    assert 3.5<lo.invert(160)['lo']<4
    assert 1.<hi.invert(160)['hi']<1.4
    assert not gap(Curve((z,z,1,4),'lower'),hi,160)['bound']
    assert gap(Curve((9*z,z,1,9),'lower'),hi,160)['best']['delta']==4.
    print('Step polynomial and raw e-values agree, continuum test synthetic pass:',r)
if __name__=='__main__':test()

