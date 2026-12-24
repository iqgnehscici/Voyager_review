"""Independent certification via integer Taylor expansion, harmonics and full spectra."""
from twin_search import part,P
from core import *
import mpmath as mp, sympy as sp
from fractions import Fraction as Q
def hosts():
    return [
      ('four',4,dict(zip(pairs(4),[5,1,1,1,0,0])),[[[0],[1,3],[2]]],Q(7,10)),
      ('split',6,dict.fromkeys([tuple(map(int,x)) for x in '01 13 02 23 12 14 24 25'.split()],1),[P,part(list(map(int,'312045')))],Q(4,5)),
      ('cross',6,dict.fromkeys([tuple(map(int,x)) for x in '01 05 02 03 12 25 24'.split()],1),[P,part(list(map(int,'052341')))],Q(4,5)),
      ('seven',7,{(0,1):1,(0,2):1,(1,2):1,(0,5):3,(0,6):3,(1,3):3,(1,4):3},[[[0,3,4],[1,5,6],[2]]],None)]
def projector(G,n):
    d=math.lcm(*map(len,G))
    X=np.zeros((n,n),dtype=int)
    for z in G:X[np.ix_(z,z)]=d//len(z)
    return wedge(X),d**2
def cert():
    rows=[]
    for name,n,w,G,t in hosts()[:3]:
        A,H,C=matrix(n,w,{(0,1,2):1});a,b=t.numerator,t.denominator
        I=sp.eye(len(A));Ai,Hi=[sp.Matrix(P.astype(int)) for P in (A,H)]
        bound=int(max(abs(A).sum(1).max(),abs(H).sum(1).max()))
        Wa=I; Wh=I
        B=0; tables=[projector(Z,n) for Z in G+[[[i] for i in range(n)]]]
        s0=I-I
        while True:
            s0+=(-sp.Rational(a,b))**B*(Wh-Wa)/sp.factorial(B)
            B+=1
            err=2*len(A)*(t*bound)**B/math.factorial(B)
            if err<Q(1,10**25):break
            Wa=Wa*Ai;Wh=Wh*Hi
        W1=(I+sp.Rational(a,b)*Hi).inv()-(I+sp.Rational(a,b)*Ai).inv()
        L=sp.Matrix(lap(n,w).astype(int))
        for zz,(K,d) in zip(['P','Q'][:len(G)]+['all'],tables):
            v=sp.trace(sp.Matrix(K)*s0)/d;d1=sp.trace(sp.Matrix(K)*W1)/d
            assert abs(float(v))>float(err) and (float(v)<0)==(zz=='P') and d1>0
            rows.append(dict(host=name,aperture=zz,lag=str(t),last_degree=B-1,error=float(err),truncated=str(v),fixed=float(v),mix=str(d1),exponential=float(d1)))
        if n==6:
            p=np.array([j for t0 in G[1] for j in t0]);l=lap(n,w);assert np.all(l[np.ix_(p,p)]==l)
    save('twin_exact',rows)
    for a in rows:print(a['host'],a['aperture'],a['fixed'],a['mix'])
def unweighted():
    rows=[]
    # Unnormalized K for one pair merging. Exact rational resolvents at s=1.
    for b in it.product([0,1],repeat=3):
        if not any(b):continue
        w={(0,1):1,(0,2):1,(1,2):1,**{(i,3):a for i,a in enumerate(b)}}
        A,H,C=matrix(4,w,{(0,1,2):1})
        S0,S1=[(sp.eye(6)+sp.Matrix(z.astype(int))).inv() for z in (A,H)]
        R=S1-S0
        for i,j in pairs(4):
            K=np.eye(4,dtype=int);K[i,j]=K[j,i]=1
            Ki=K*(2-(K.sum(0)>1))
            f=sp.trace(R);c=sp.trace(R*sp.Matrix(wedge(K)));d=sp.trace(R*sp.Matrix(wedge(Ki)))/4
            assert 0<=d<=f
            rows.append(dict(neighbors=''.join(str(i) for i,a in enumerate(b) if a),merge=str(i)+str(j),before=str(f),weighted=str(d),after_raw=str(c),gain_raw=float(c-f)))
    save('twin_raw',rows)
    print('unweighted gain',max(rows,key=lambda a:a['gain_raw']))
def opnorm(S):return abs(np.linalg.eigvalsh(S)).sum()
def op(E,V,x):return (V*x)@V.T
def grid():
    rows=[]
    for name,n,w,G,t in hosts()[:3]:
        A,H,C=matrix(n,w,{(0,1,2):1})
        d=np.diag(lap(n,w)).max();Z=[np.divide(*projector(gt,n)) for gt in G]+[np.eye(len(A))]
        eig=[la.eigh(X) for X in (H,A)]
        def tr(f):
            return sum(sign*op(E,V,f(E)) for (E,V),sign in zip(eig,[1,-1]))
        for s in [1.,.1,10.]:
            W=tr(lambda x:s/(s+x))
            for k in range(10):
                h=2.**-k
                F=lambda a:tr(lambda x:s*a/np.expm1(a*(s+x)))
                D=F(h);S=(4*D-F(2*h))/3
                tlim=s*h*h*np.trace(C)/12;slim=s*h**4*(s+4*d)**2*np.trace(C)/60
                e1,e2=opnorm(D-W),opnorm(S-W)
                assert e1<tlim and e2<slim
                row=dict(host=name,s=s,h=h,d=d,tr_C=np.trace(C),trapezoid_err=e1,simpson_err=e2,trapezoid_cap=tlim,simpson_cap=slim,ratio_2=e1/tlim,ratio_4=e2/slim)
                for z,label in zip(Z,['P','Q'][:len(G)]+['all']):
                    for x,T in zip(['exact','trapezoid','simpson'],[W,D,S]):row[x+'_'+label]=np.trace(T@z)
                rows.append(row)
    save('twin_quadrature',rows)
    print('limits',max(x['ratio_2'] for x in rows),max(x['ratio_4'] for x in rows),min(x['simpson_cap']-x['simpson_err'] for x in rows))
def dark():
    name,n,w,G,t=hosts()[3]
    A,H,C=matrix(n,w,{(0,1,2):1});Z,d=projector(G[0],n)
    # Obtain the denominator independently from the complete lift.
    a=sp.Matrix(A.astype(int));f=sp.Matrix(bd(n,[(0,1,2)]))
    V=sp.Matrix.hstack(*(a**j*f for j in range(4)))
    assert V.rank()==4
    M=(V.T*V).inv()*V.T*a*V
    assert V*M==a*V
    s=sp.Symbol('s');K=s*sp.eye(4)+M
    assert (sp.Matrix(Z)*f)[0]==1
    num=sp.expand((sp.Matrix(Z)*V*K.adjugate()[:,0])[0]);den=sp.expand(K.det())
    assert (sp.Matrix(Z)*V*K.adjugate()[:,0]).applyfunc(sp.expand)==(sp.Matrix(Z)*f*num).applyfunc(sp.expand)
    print('dark',num,den)
    assert num==s**3+30*s**2+192*s-144
    mp.mp.dps=70
    s=mp.findroot(lambda x:x**3+30*x**2+192*x-144,.67)
    Zm=mp.matrix(Z.tolist())/d
    def eig(X):
        E,V=mp.eigsy(mp.matrix(X.tolist()))
        Q=V.T*Zm*V
        return [(e,Q[i,i]) for i,e in enumerate(E)]
    weights=[(x,a*c) for X,c in ((A,-1),(H,1)) for x,a in eig(X)]
    def score(f):return mp.fsum(a*f(s+x) for x,a in weights)
    assert abs(score(lambda x:s/x))<mp.mpf('1.e-60')
    G=lambda h:score(lambda x:s*h/mp.expm1(h*x))
    mid=lambda h:score(lambda x:s*h/(2*mp.sinh(h*x/2)))
    rows=[]
    for j in range(16):
        h=mp.mpf(2)**(-j)
        rows.append(dict(s=str(s),h=float(h),trapezoid=float(G(h)),midpoint=float(mid(h)),simpson=float((4*G(h)-G(2*h))/3),geometric_over_asymptotic=float(G(h)/(-s*h*h*7/54)),midpoint_over_asymptotic=float(mid(h)/(s*h*h*7/108))))
    save('twin_dark',rows)
    print(rows[-1])
if __name__=='__main__':cert();unweighted();grid();dark()
