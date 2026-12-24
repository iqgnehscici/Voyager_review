"""Development only. Look for four-site exact interventions retaining hidden order."""
import sympy as s
from itertools import combinations,permutations
import math
N=4
e=s.eye(N)
eyes=[e[:,i] for i in range(N)]
v=(4*eyes[1]-s.ones(N,1))/s.sqrt(12)
def gate(j,k,p):
    return e-p*(eyes[j]-eyes[k])*(eyes[j]-eyes[k]).T
def area(j,k,p):
    # On centered R^4 the Hodge dual of ^2 gate equals det(gate) times inverse transpose.
    return e-p*(2*e-(eyes[j]-eyes[k])*(eyes[j]-eyes[k]).T)
def chain(gs,a=0):
    z=e
    for j,k,p in gs:z=(area if a else gate)(j,k,p)*z
    return z
def project(P,C):
    h=chain(C,1)*v;d=chain(P,1).T*v
    full=(h.T*d)[0]
    signed=[]
    for a,b in combinations(range(4),2):
        u=eyes[a]-eyes[b]
        signed.append((u.T*h)[0]*(u.T*d)[0]/2)
    return [s.simplify(t) for t in [full]+signed]
if __name__=='__main__':
    f=s.Rational;h=f(1,2)
    for perm in [tuple([2,3,0]),tuple([2,0,3])]:
        P=[(1,x,p) for x,p in zip(perm,[h,f(1,3),f(1,4)])]
        print(P,chain(P))
        assert chain(P)[1,:]==s.ones(1,4)/4
        for r in [None]+list(combinations(range(4),2)):
            C=[(*r,h)] if r else []
            print(C,project(P,C))
