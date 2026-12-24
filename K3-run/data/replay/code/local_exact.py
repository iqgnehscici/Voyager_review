"""Zero rounding in the five-slot leakage check. Direct power series in the full permutation law."""
from itertools import permutations
from fractions import Fraction as F
import math,json
from pathlib import Path
import sympy as sy
states=list(permutations(range(5)))
idx={p:i for i,p in enumerate(states)}
edges=[(0,1,15),(0,2,3),(0,4,1),(1,3,5),(2,3,28)]
Q=sum(c for i,j,c in edges)
images=[]
for i,j,w in edges:
    b=list(range(5));b[i],b[j]=j,i
    images.append((w,[idx[tuple(b[x] for x in p)] for p in states]))
D=(4,2,3);st=set(D)
def sign(p):
    d=[p[j] for j in D]
    if set(d)!=st:return 0
    return (-1)**sum(d[i]>d[j] for i in range(3) for j in range(i+1,3))
# (4,2,3) is an even reordering of (2,3,4).
A=[sign(p) for p in states];W=[s*(p[4]!=4) for p,s in zip(states,A)]
assert A[0]==1 and W[0]==0
def step(v):
    return [sum(w*v[pi[j]] for w,pi in images)-Q*v[j] for j in range(120)]
def series():
    t=F(1,6);v=[1]+[0]*119;term=F(1)
    m=142;a=F(0);c=F(0)
    for j in range(m+1):
        a+=term*sum(x*y for x,y in zip(v,A))
        c+=term*sum(x*y for x,y in zip(v,W))
        v=step(v);term*=t/F(j+1)
    err=120*term*(2*Q)**(m+1)
    assert c>err and err<F(1,10**44)
    return a,c,err
def exp_res():
    # s=6. Exact rational elimination on the 120-state unnormalized generator.
    G=sy.eye(120)*(Q+6)
    for w,pi in images:
        for j,k in enumerate(pi):G[k,j]-=w
    p=G.inv(method='DM')[:,0]*6
    assert sum(p)==1 and min(p)>0
    a=p.dot(sy.Matrix(A));c=p.dot(sy.Matrix(W))
    assert c<0
    return a,c
if __name__=="__main__":
    a,c,err=series();q,w=exp_res()
    quick=dict(A=float(a),F=float(a-c),W=float(c),bound=float(err),A_exponential=float(q),W_exponential=float(w))
    print(quick)
    Path('checks/leakage.json').write_text(json.dumps(dict(**quick,lag='1/6',edges=edges,patch='4|23',Wlo=str(c-err),Whi=str(c+err),Aexp=str(q),Wexp=str(w)),indent=2)+'\n')

