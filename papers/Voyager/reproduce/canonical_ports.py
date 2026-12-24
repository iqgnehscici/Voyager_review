"""Basis-controlled diagnostic for the single-face sign census.

This is a post-replay numerical audit. It does not replace the locked search.
No cached spectrum, graph generator or Voyager functions are read. Each
eigenspace of the labelled vertex Laplacian is given a deterministic basis by
projecting the coordinate vectors in site order and applying Gram-Schmidt.
The witness still depends on the labelling. The theorem tests existence.
"""
from itertools import combinations, product
import csv
import sys
import numpy as np


def basis(L):
    eig,u=np.linalg.eigh(L)
    if eig[1]<1e-8:
        return None
    columns=[]
    val=[]
    first=1
    while first<len(eig):
        last=first+1
        while last<len(eig) and abs(eig[last]-eig[first])<1e-9:
            last+=1
        space=u[:,first:last]
        project=space@space.T
        chosen=[]
        for j in range(len(eig)):
            v=project[:,j].copy()
            for k in range(2):
                for c in chosen:
                    v-=c*np.dot(v,c)
            norm=np.linalg.norm(v)
            if norm<1e-8:
                continue
            chosen.append(v/norm)
            if len(chosen)==last-first:
                break
        if len(chosen)!=last-first:
            raise ArithmeticError("failed eigenspace basis")
        columns.extend(chosen)
        val.extend([np.mean(eig[first:last])]*len(chosen))
        first=last
    U=np.array(columns).T
    if np.max(abs(L@U-U*np.array(val)))>1e-8 or np.max(abs(U.T@U-np.eye(U.shape[1])))>1e-8:
        raise ArithmeticError("unstable eigenspace")
    return np.array(val),U


def check(n,host,L,same):
    b=basis(L)
    if b is None:
        return
    a,U=b
    edges=list(combinations(range(n-1),2))
    x=np.array([a[i]+a[j] for i,j in edges])
    u=np.array([((U[0,i]-U[1,i])*(U[1,j]-U[2,j])-
                 (U[0,j]-U[1,j])*(U[1,i]-U[2,i]))/np.sqrt(3) for i,j in edges])
    if abs(np.dot(u,u)-1)>1e-9:
        raise ArithmeticError("not a unit boundary")
    z=[i for i in range(len(u)) if abs(u[i])>1e-8]
    lam=min(x[z])
    if same:
        if np.linalg.norm((x-lam)*u)>1e-8:
            raise ArithmeticError("equal exits but boundary not invariant")
        sel=None
    else:
        candidates=[(i,j) for i in z if x[i]-lam<1e-8 for j in z
                    if x[j]-lam>1e-8 and set(edges[i]).intersection(edges[j])]
        def weight(pair):
            i,j=pair
            return abs(u[i]*u[j])*(x[j]-lam)
        best=max(map(weight,candidates))
        sel=min(c for c in candidates if weight(c)>=best-1e-10)
    for g in (.25,.75,1.):
        h,V=np.linalg.eigh(np.diag(x)-6*g*np.outer(u,u))
        for t in (.05,.5,2.):
            C=(V*np.exp(-t*h))@V.T-np.diag(np.exp(-x*t))
            y=np.linalg.eigvalsh(C if same else C[np.ix_(sel,sel)])
            if not (y[0]>-2e-12 if same else y[0]<-2e-13 and y[-1]>2e-13):
                raise ArithmeticError((n,host,g,t,y))
            yield [n,host,same,g,t,y[0],y[-1],"" if same else y[0]*y[-1],
                   "" if same else sel[0],"" if same else sel[1],False]


if __name__=="__main__":
    out=csv.writer(sys.stdout)
    out.writerow("n host same g t low high det i j small".split())
    fixed={(0,1),(1,2),(0,2)}
    for n in [4,5,6]:
        free=[c for c in combinations(range(n),2) if c not in fixed]
        for bits in product([0,1],repeat=len(free)):
            W=np.zeros((n,n))
            for i,j in fixed.union({e for e,b in zip(free,bits) if b}):
                W[i,j]=W[j,i]=1
            same=bool(np.all(W[0,3:]==W[1,3:]) and np.all(W[1,3:]==W[2,3:]))
            out.writerows(check(n,"".join(map(str,bits)),np.diag(W.sum(axis=0))-W,same))
