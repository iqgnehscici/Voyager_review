"""T39, real static three-bin photographs on controlled permutation models."""
import math, numpy as np, csv, json
from pathlib import Path
from itertools import combinations, product
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm
from echo_core import B, J, perm, ROOT
OUT=ROOT/'results'/'photo'
OUT.mkdir(parents=True,exist_ok=True)
def save(name,rows):
    rows=list(rows)
    with (OUT/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,dict.fromkeys(k for row in rows for k in row))
        w.writeheader();w.writerows(rows)
def dump(name,x):
    (OUT/(name+'.json')).write_text(json.dumps(x,indent=2,default=lambda v:v.item(),allow_nan=False)+'\n')
def face(f,theta,x):
    return [(r,x*t) for r,t in ([(r,theta) for r in combinations(f,2)]+[(f,1-theta),(f[::-1],1-theta)]) if t*x]
def full(N,ev):
    # Oriented tags (allow coincidences), brute force
    I=np.arange(N);X=np.arange(N*N)
    L=np.zeros((N,N));u=[];v=[];w=[]
    for f,b in ev:
        g=perm(N,f);L[g,I]+=b;L[I,I]-=b
        a=(g[:,None]*N+g[None,:]).ravel()
        k=np.nonzero(a!=X)[0]
        u.extend(a[k]);v.extend(k);w.extend(np.full(len(k),b))
    mat=sp.coo_matrix((w,(u,v)),shape=(N*N,N*N)).tocsr()
    return L,mat-sp.diags(np.array(mat.sum(axis=0))[0])
def basis():
    # 5 projections: moved-count contrast, signed flux, and three returns
    I=np.eye(3)
    return np.array([-I,B@J@B.T/np.sqrt(2),*[np.diag(t-1/3) for t in I]])
def factors():
    G=basis()
    return np.einsum('iab,icd->iacbd',G,G).reshape(5,9,9)
def report_mom(Z,C):
    n=Z.sum()/3
    mu=np.einsum('aij,ij->a',basis(),Z)
    D=3*n+mu[0]
    m2=np.einsum('aij,ij->a',factors(),C)
    A=3*m2[2:].sum();js=m2[1];vD=m2[0]-mu[0]**2
    vals=dict(D=D,J=mu[1],R0=mu[2],R1=mu[3],R2=mu[4],A=A,J2=js,varD=vD)
    vals.update(gap=A-js-(D*D+vD)/(2*(6*n-1)),
                biasgap=A-js+mu[1]**2-vD/2,
                areaerr=A-3*(mu[2:]@mu[2:])-js+mu[1]**2-vD/2)
    return vals
def pair(p,col):
    I=np.eye(3)[col]
    T=np.kron(I,I)
    n=len(col)
    S=I.copy();C=T.copy()
    for L,L2 in p:
        S=expm(L)@S
        C=expm_multiply(L2,C)
    Z=I.T@S
    return Z,report_mom(Z,T.T@C)
