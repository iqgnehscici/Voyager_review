"""T39c auxiliary exact finite counts for calibrated disjoint triples.
Floating probabilities, with integer hypergeometric multiplicities. No data selection.
"""
from photo_core import *
from itertools import permutations
from collections import defaultdict
def small(n):
    x=n**(-2/3);q=math.exp(-3*x)
    base=[]
    for r in permutations(range(3)):
        even=r in ((0,1,2),(1,2,0),(2,0,1))
        alt=(1+2*q if r==(0,1,2) else 1-q)/3 if even else 0.
        null=(1+q*q+(4 if r==(0,1,2) else -2)*q)/6 if even else (1-q*q)/6
        base.append((tuple(np.eye(3,dtype=int)[list(r)].ravel()),np.array([null,alt])))
    P={(0,)*9:np.ones(2)}
    for _ in range(n):
        Q=defaultdict(lambda:np.zeros(2))
        for z,u in P.items():
            for r,v in base:Q[tuple(a+b for a,b in zip(z,r))]+=u*v
        P=Q
    assert max(abs(sum(P.values())-1))<1e-11
    for mode in ['uniform','active']:
        lookup=[math.comb(3*n,k) for k in range(3*n+1)]
        acc=defaultdict(float)
        for z,v in P.items():
            D=3*n-sum(z[::4])
            cap=z if mode=='uniform' else tuple(x if i%4 else 0 for i,x in enumerate(z))
            k0=-1 if mode=='uniform' else D
            den=sum(cap)
            sets=[[(j,math.comb(x,j)) for j in range(x+1)] for x in cap]
            for items in product(*sets):
                zz,m=zip(*items)
                prob=math.prod(m)/math.comb(den,sum(zz))
                acc[(k0,zz)]+=(v[1]-v[0])*prob
        d=np.zeros(3*n+1)
        for (k0,z),w in acc.items():
            k=sum(z)
            if k==k0:d[k:]+=abs(w)
            else:d[k]+=abs(w)
        assert max(d)<=2.0000000001 and min(np.diff(d))>-1e-10
        for k,err in enumerate(.5-.25*d):
            yield dict(n=n,x=x,mode=mode,k=k,error=err)
if __name__=='__main__':
    h=[r for n in (3,4,6) for r in small(n)]
    save('finite_camera',h)
    for z in h:
        if z['k'] in [0,z['n'],3*z['n']]:print(z)
