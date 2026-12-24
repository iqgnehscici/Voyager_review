"""Independent rational calculation of the six-site transfer, the shared-cap
counterexample, and an exact count of arbitrary-sign reversals through d=9."""
from itertools import combinations
from pathlib import Path
import sympy as sp
import json
def model(N,w,faces,bins):
    I=sp.eye(N)
    e=list(combinations(range(N),2))
    L=sum((q*(I[:,i]-I[:,j])*(I[:,i]-I[:,j]).T for q,(i,j) in zip(w,e)),sp.zeros(N))
    def wedge(x,y):return sp.Matrix([x[i]*y[j]-x[j]*y[i] for i,j in e])
    A=sp.Matrix.hstack(*[wedge(L[:,i],I[:,j])+wedge(I[:,i],L[:,j]) for i,j in e])
    V=sp.Matrix.hstack(*[wedge(I[:,i]-I[:,k],I[:,j]-I[:,k]) for i,j,k in faces])
    cells=[[i for i,m in enumerate(bins) if m==t] for t in range(3)]
    x,y,z=[sum((I[:,i] for i in c),sp.zeros(N,1))/len(c) for c in cells]
    v=wedge(x-z,y-z)
    return A,V,v
def six():
    E={'01','12','14','15','23','24','25'}
    w=[int(str(i)+str(j) in E) for i,j in combinations(range(6),2)]
    A,U,z=model(6,w,[(1,2,4)],[0,1,2,1,2,0])
    q=sp.Symbol('q')
    def resolvent(W,v,s):
        return (W+sp.eye(W.rows)*s).inv(method='DM')*v
    s=[sp.Rational(4,5),sp.S(1),sp.S(4)]
    col=resolvent(A,U,q)
    alpha=sp.factor(z.dot(col))
    beta=sp.factor(U.dot(col)/3)
    gain=sp.factor(2*alpha**2/z.dot(z)/(1-6*beta))
    G=[]
    for a in s:
        direct=sp.factor(z.dot(resolvent(A-2*U*U.T,z,a)-resolvent(A,z,a))/z.dot(z))
        assert direct==gain.subs(q,a)
        G.append(direct)
    signs={'exponential':G[0]*s[0],'two_stage':(G[1]-G[2])*sp.Rational(4,3)}
    assert signs['exponential']>0 and signs['two_stage']<0
    return dict(transfer=str(alpha),normalizer=str(1/sp.sqrt(z.dot(z)*3)),beta=str(beta),
                G=list(map(str,G)),signs={key:str(h) for key,h in signs.items()})
def adversary():
    w=[sp.Rational(x,1000) for x in [758,943,1057,44,2190,943,1057,44,2190,1042,1,2292,511,1329,500]]
    A,U,z=model(6,w,[(0,1,2),(0,1,3)],[0,1,0,0,2,2])
    h=sp.Rational(379,1000)
    p=sp.Symbol('u')
    gains=[]
    for rate in (1,2):
        v=(A+sp.eye(A.rows)*rate).inv()
        a=U.T*v*z;K=U.T*v*U
        W=sp.diag(2*p,4*h-2*p)
        gains.append(sp.factor((a.T*(sp.eye(2)-W*K).inv()*W*a)[0]/z.dot(z)))
    D=sp.factor(gains[1]-gains[0])
    vals=[D.subs(p,k) for k in (0,h,2*h)]
    assert vals[0]>0>vals[1] and vals[2]>0
    roots=sp.Poly(D.as_numer_denom()[0]).intervals(eps=sp.Rational(1,10**10),inf=0,sup=h*2)
    assert len(roots)==2
    return dict(value=list(map(str,vals)),decimal=list(map(float,vals)),rational=str(D),zero_intervals=str(roots))
def construction():
    e={}
    for d in range(3,10):
        c=sp.Symbol('s')
        r=[sp.Rational(j+1,d-1) for j in range(d-2)]
        lam=[2+sp.Rational(j+1,10*d*(d+2)) for j in range(d)]
        R=sp.prod(c-v for v in r)/sp.prod(c+l for l in lam)
        z=[sp.cancel((c+l)*R).subs(c,-l) for l in lam]
        assert sum(z)==0 and sum(x*l for x,l in zip(z,lam))==-1
        assert sp.cancel(sum(x/(c+l) for x,l in zip(z,lam))-R)==0
        e[d]=dict(degree=d-2,sign_changes=2*(d-2),roots=list(map(str,r)),amplitude=str(1/sum(map(abs,z))))
    return e
if __name__=='__main__':
    a=six();b=adversary();c=construction()
    print(a);print(b['decimal'],b['zero_intervals'])
    Path('checks/exact_tracer.json').write_text(json.dumps(dict(six=a,cap=b,residues=c),indent=2)+'\n')

