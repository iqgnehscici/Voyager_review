"""Develop a small set of exact finite mixing tiles. One location per cell is the resource unit."""
import numpy as np
from itertools import combinations,permutations
from functools import lru_cache
@lru_cache(None)
def conveyor(r):
    c=np.zeros((2*r,2*r))
    x=np.r_[np.ones(r),np.zeros(r)]
    for a in range(r):
        for b in range(r,r*2):
            v=(x[a]-x[b])**2/4
            d=(c[a,a]+c[b,b])/2; z=c[a,b]
            c[a]=c[b]=(c[a]+c[b])/2
            c[:,a]=c[:,b]=(c[:,a]+c[:,b])/2
            c[a,a]=c[b,b]=d+v;c[a,b]=c[b,a]=z-v
            x[a]=x[b]=(x[a]+x[b])/2
    return x[r:].mean(), c[:r,:r].sum()/r
P=np.eye(4)-.25
E=np.eye(4)
def outer(x,y):return np.outer(x,y)
def cov(x,y):return outer(x.flat,y.flat)
def conj(m,v):
    M,V=0.,0.
    for f in permutations(range(4)):
        f=np.array(f)
        K=E[f,:]
        T=np.kron(K,K)
        M=M+K@m@K.T
        V=V+T@v@T.T
    return np.r_[M.flatten(),V.flatten()]/24
def symTile(r,perm=(),fair=None,p=.5):
    s,t=conveyor(r);S=E.copy();V=np.zeros((16,16))
    for a,b in perm:
        h=E[a]-E[b]
        S-=s*outer(h,h);V+=t*cov(outer(h,h),outer(h,h))
    if fair:
        i,j=fair
        assert not (i,j) in perm
        h=E[i]-E[j]; T=E-p*outer(h,h); TT=np.kron(T,E)
        # independent uniform within-cell shuffle of output before the extra pairs
        V=TT@V@TT.T
        for x,y in ((x,y) for x in range(4) for y in range(4)):
            K=outer(h,E[x]-E[y])
            V+=p*(1-p)*S[i,x]*S[j,y]*cov(K,K)
        S=T@S
    return conj(S-.25,V)
def system(r):
    I=conj(P,np.zeros((16,16)))
    D=symTile(r,((0,1),(2,3)))
    B=symTile(r,((0,1),),(0,2))
    C=symTile(r,((0,1),(2,3)),(0,2))
    H=symTile(r,(),(0,2))
    U=conj(P*0,np.kron(P,P)/3)
    return np.vstack((np.array([I,D,B,C,U]).T,np.ones((1,5)))),np.r_[U*.75,1.]
def solve(r):
    X,y=system(r); a=np.linalg.lstsq(X,y,rcond=None)[0]
    return np.r_[r,conveyor(r),a,abs(X@a-y).max()]
if __name__=='__main__':
    for r in (1,2,3,4,5,6,8,9,12,16,20,25,28,36,49,64,81,100,120,144,196,256):
        print(' '.join('%.5g'%x for x in solve(r)))
