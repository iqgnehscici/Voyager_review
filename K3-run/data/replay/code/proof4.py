"""Certificate of the cooperative four-site response. No floating-point sign tests.
Handles all 24 labeled permutations, and independently the six oriented pairs.
"""
from itertools import combinations, permutations,product
from pathlib import Path
from fractions import Fraction as F
import json,math
import sympy as s
q=s.Rational
faces=[(0,1,2),(0,1,3)]
edges=list(combinations(range(4),2))
def giv(x):
    return [float(i) for i in x]
def wedge(a,b):
    return s.Matrix([a[i]*b[j]-a[j]*b[i] for i,j in edges])
I=s.eye(4);e=[I.col(i) for i in range(4)]
pairs=[(e[i],e[j]) for i,j in edges]
w=[15,q(5,4),1,1,1,1]
cells=[(0,3),(1,),(2,)]
M=sum(((e[i]-e[j])*(e[i]-e[j]).T*rate for rate,(i,j) in zip(w,edges)),s.zeros(4))
A=s.Matrix.hstack(*[wedge(M*x,y)+wedge(x,M*y) for x,y in pairs])
u,v=[wedge(e[i]-e[k],e[j]-e[k])/s.sqrt(3) for i,j,k in faces]
z=wedge((e[0]+e[3])/2-e[2],e[1]-e[2])/s.sqrt(2)
if z.dot(u)<0: z=-z
c=s.sqrt(q(2,3))/3
assert (u.dot(z),v.dot(z),u.dot(v),z.dot(z))==(3*c,0,q(1,3),1)
assert A*u==q(73,2)*u
assert s.simplify(v.dot(A*z)/c)==q(3,4)
# Test the three spectral coefficients via recurrence and initial moments.
r=s.sqrt(3081);slow=(89-r)/4;fast=(89+r)/4
rho=(r-54)/(2*r)
assert (A-q(73,2)*s.eye(6))*(A-fast*s.eye(6))*(A-slow*s.eye(6))*z==s.zeros(6,1) or s.simplify((A-q(73,2)*s.eye(6))*(A-fast*s.eye(6))*(A-slow*s.eye(6))*z)==s.zeros(6,1)
for n in range(3):
    assert s.simplify(v.dot(A**n*z)/c-q(73,2)**n+rho*slow**n+(1-rho)*fast**n)==0
def permutation_generator(g,h):
    # rates in quarter units, columns index the departure state
    states=list(permutations(range(4)))
    Q=s.zeros(24)
    updates=[]
    for (i,j),rate in zip(edges,w):
        rem=rate-sum(a for a,f in zip([g,h],faces) if i in f and j in f)
        assert rem>=0 and int(4*rem)==4*rem
        move=list(range(4));move[i],move[j]=j,i;updates.append((move,int(4*rem)))
    for face,rate in zip(faces,[g,h]):
        for direction in [1,-1]:
            move=list(range(4))
            for a,i in enumerate(face):move[i]=face[(a+direction)%3]
            updates.append((move,4*rate))
    for j,x in enumerate(states):
        for move,rate in updates:
            i=states.index(tuple(move[t] for t in x))
            Q[i,j]+=rate;Q[j,j]-=rate
    assert Q==Q.T and s.ones(1,24)*Q==s.zeros(1,24)
    R=s.Matrix([sum(q(1,len(cell)) for cell in cells for i in cell if x[i] in cell) for x in states])
    return Q/4,R
def polynomial(G,a,b,t,n):
    # For PSD G, ||e^{-tG} - Taylor_n|| <= (t*||G||)^{n+1}/(n+1)! by scalar Lagrange.
    uval=b.copy();total=a.dot(b)
    for k in range(1,n+1):
        uval=(-t/k)*(G*uval)
        total+=a.dot(uval)
    row=max(sum(abs(G[i,j]) for j in range(G.cols)) for i in range(G.rows))
    bound=sum(abs(x) for x in a)*sum(abs(x) for x in b)*(t*row)**(n+1)/s.factorial(n+1)
    return total,bound
def all_cases():
    res={};t=q(1,2);n=128
    for g,h in [(0,0),(1,0),(0,1),(1,1)]:
        H=A-6*g*u*u.T-6*h*v*v.T
        G,R=permutation_generator(g,h)
        # Permutation second moment uses the full 24-state stochastic generator, independently.
        second=R.applyfunc(lambda x:x*x)
        f,err=polynomial(-G,second,s.eye(24).col(0),t,n)
        ff,ee=polynomial(H,z*s.sqrt(8),z*s.sqrt(8),t,n)
        xexp=(z.T*((s.eye(6)+t*H).inv()-(s.eye(6)+t*A).inv())*z)[0]
        if g+h==0:base=f;ref=ff;er0=err;ee0=ee
        X=f-base; Err=err+er0
        assert s.simplify(X-(ff-ref)/8)==0 and Err<q(1,10**25) and (ee+ee0)/8<q(1,10**25)
        if g+h==1:assert X-Err>0
        if g+h==2:assert X+Err<0
        if g+h>0:assert xexp>0
        res[str(g)+str(h)]=dict(fixed=float(X),error=float(Err),lower=str(X-Err),upper=str(X+Err),exp_exact=str(xexp),exp=float(xexp))
    return res
if __name__=='__main__':
    a=all_cases()
    Path('checks/witness.json').write_text(json.dumps(a,indent=2)+'\n')
    print('Centered exponents and moments verified. Independent Taylor polynomials agree exactly.')
    for k,vv in a.items():print(k,{j:vv[j] for j in ['fixed','error','exp']})

