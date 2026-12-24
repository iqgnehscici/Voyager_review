"""Open numerical search. No rates or frequencies interpreted statistically."""
from itertools import combinations,permutations
from functools import lru_cache
import numpy as np
from scipy.linalg import eigh
from exchange import pairs,lap
@lru_cache(None)
def pos(n,k):
    # One distinguished mark and k-1 exterior marks.
    S=[(j,*A) for A in combinations(range(n),k-1) for j in range(n) if j not in A]
    ix={a:i for i,a in enumerate(S)}
    Ts=[]
    for u,v in combinations(range(n),2):
        f=np.arange(n);f[u],f[v]=v,u
        T=np.eye(len(S))
        for j,seq in enumerate(f[np.array(S)]):
            x,y=seq[0],seq[1:]
            a=np.count_nonzero(np.tril(y[:,None]<y[None,:]))
            T[ix[(x,*sorted(y))],j]-=(-1)**a
        Ts.append(T)
    return np.array(Ts),np.array(S)
def run(n,k,w,ts):
    T,S=pos(n,k)
    l,U=eigh(lap(n,w));l[0]=0
    e,V=eigh(np.tensordot(w,T,1))
    F=V**2@np.exp(-e[:,None]*ts)
    # principal minors using Cauchy-Binet with exponents referred to slowest k eigenvalues
    C=np.array(list(combinations(range(n),k)))
    W=U[S[:,None,:,None],C[None,:,None,:]]
    A=np.linalg.det(W)**2@np.exp(-l[C].sum(1)[:,None]*ts)
    return A-F,A,F,S
if __name__=="__main__":
    rng=np.random.default_rng(416)
    for n,k,repeat in [(4,3,2000),(5,3,2000),(5,4,2000),(6,3,2000),(6,4,1500),(7,3,1000),(7,4,1000),(7,5,700),(8,3,600)]:
        ma=-100.
        for i in range(repeat):
            w=np.exp(rng.uniform(-6.,4.,n*(n-1)//2))*(rng.random(n*(n-1)//2)>.3)
            w=w+1.e-6
            ts=2.**np.arange(-8.,10.)/max(w)
            diff,A,F,S=run(n,k,w,ts)
            row,col=np.unravel_index(np.argmax(diff),diff.shape)
            if diff[row,col]>ma:
                ma=diff[row,col]
                det=[np.round(w*ts[col],9).tolist(),S[row].tolist(),A[row,col],F[row,col]]
        print(n,k,ma,det,flush=True)

