"""Bayes-error envelopes via disclosure and suppression of within-bin likelihoods.

The two finite vectors need not be normalized. All probability calculations use
integers or rational arithmetic. Logs are not needed for the grouping. Native
code squares the long nonnegative histograms only. See Detector.tex.
"""
import ctypes,math,bisect
from array import array
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

M=1<<60
D=1<<160
EPS=1<<40
lib=ctypes.CDLL(str(Path("build/square.so").resolve()))
sq=lib.square_hist
sq.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p]
sq.restype=None
def trim(h):
    lo,v=h
    a=0;b=len(v)
    while a<b and not v[a]:a+=1
    while b>a and not v[b-1]:b-=1
    return lo+a,v[a:b]
def twice(h):
    lo,y=h
    if not y:return 2*lo,y
    n=len(y)
    v=array("Q",[0])*(2*n-1)
    assert v.itemsize==8
    sq(n,y.buffer_info()[0],v.buffer_info()[0])
    return trim((lo*2,v))
def overlap(P,Q):
    u,a=P;v,b=Q
    return sum(min(a[i-u],b[i-v]) for i in range(max(u,v),min(u+len(a),v+len(b))))
def pack(tab):
    if not tab:return 0,array('Q')
    lo=min(tab)
    return trim((lo,array('Q',(tab.get(j,0) for j in range(lo,max(tab)+1)))))
class Grid:
    """Ratio thresholds t_j/D obtained by repeated floor, within 2^-40 relative."""
    def __init__(self,R):
        assert R>=1
        self.R=R
        p=[D];m=[D]
        while p[-1]<D*(2*M):p.append((p[-1]*(R+1))//R)
        while m[-1]*2*M>D:m.append((m[-1]*R)//(R+1))
        # Every previous value is <=D*b^j and >=D*b^j(1-2^-40),
        # since each of <2^24 steps loses <2^-70 relative.
        assert max(len(m),len(p))<1<<24 and m[-1]>=1<<70
        self.left=1-len(m)
        self.t=m[:0:-1]+p
        self.small=m
        assert all(y>x for x,y in zip(self.t,self.t[1:]))
    def bucket(self,a,b):
        i=bisect.bisect_right(self.t,b*D//a)-1
        assert i>=0 and self.t[i]*a<=b*D<self.t[i+1]*a
        return i+self.left
    def compress(self,pairs):
        X=defaultdict(int);Y=defaultdict(int);Z=defaultdict(int)
        tp=tq=0
        for a,b in pairs:
            tp+=a;tq+=b
            if not a or not b:continue
            j=self.bucket(a,b)
            X[j]+=a;Y[j]+=b
        assert tp<=M and tq<=M
        for j in X:
            a=X[j];b=Y[j]
            x,y=self.t[j-self.left:j-self.left+2]
            z=b*D-x*a
            # Lower experiment, first arm masses of both endpoints rounded down.
            Z[j+1]+=z//(y-x)
            Z[j]+=a-z//(y-x)-int(z%(y-x)!=0)
        return (2*M-tp-tq),pack(X),pack(Y),pack(Z)
    def under(self,Z,L):
        # Product of the actual endpoint ratios >= b^sum(j)*(1-L*2^-40).
        # For a negative sum use the reciprocal table, extended by downward steps.
        j,a=Z
        while len(self.small)<=-j and self.small[-1]:
            self.small.append((self.small[-1]*self.R)//(self.R+1))
        t=self.small
        s=sum((D if i>=0 else t[-i] if -i<len(t) else 0)*w for i,w in enumerate(a,j))
        return F(s*(EPS-L),D*EPS*2*M)
    def bounds(self,pairs,levels):
        assert all(L>0 and L&(L-1)==0 and L<EPS for L in levels)
        loss,X,Y,Z=self.compress(pairs)
        A=sum(X[1]);B=sum(Y[1])
        # At each squaring, truncate to Q60. Cumulative mass loss on common support:
        # <= 2*old_loss + sum(before)^2/M - sum(after) in units of 1/M.
        histloss=0
        L=1
        while True:
            if L in levels:
                low=self.under(Z,L)
                high=min(F(1,2),F(overlap(X,Y)*M+histloss+L*loss*M,2*M*M))
                assert 0<=low<=high
                yield L,low,high
            if L==max(levels):break
            X,Y,Z=twice(X),twice(Y),twice(Z)
            a=sum(X[1]);b=sum(Y[1])
            histloss=2*histloss+A*A+B*B-(a+b)*M
            assert histloss>=0
            A=a;B=b;L*=2
@lru_cache(None)
def grid(r):return Grid(r)
def test():
    from itertools import product
    import random
    rng=random.Random(3778)
    total=0
    for j in range(20):
        n=rng.choice([2,3,6,9])
        p=[rng.randrange(0,10) for k in range(n)]
        q=[rng.randrange(0,10) for k in range(n)]
        if not sum(p) or not sum(q):continue
        pairs=[(M*a//sum(p),M*b//sum(q)) for a,b in zip(p,q)]
        for L,lo,hi in grid(32).bounds(pairs,[1,2,4]):
            a=sum(p)**L;b=sum(q)**L
            true=F(sum(min(math.prod(p[k] for k in w)*b,math.prod(q[k] for k in w)*a)
                      for w in product(range(n),repeat=L)),2*a*b)
            assert lo<=true<=hi
            total+=1
    assert total>=45
    print("exhaustive comparisons",total)
if __name__=='__main__':test()

