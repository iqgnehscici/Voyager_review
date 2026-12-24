"""T22. Exact integer checks of the quartic observable and binary kernel.
Floating point only for the complementary spectrum and the separate T20 angle regression.
"""
import tricolor
from restore_exact import *
from restore_fft import compress,step
from gridlaw import fourier
from math import factorial as fac,comb
from collections import Counter
from fractions import Fraction as F
from scipy.linalg import null_space
tricolor.OUT=Path('results/flow')
def D0(t,n): # numerator over 2*n^2*(3n-2)
    x=[u-n//3 for row in rows(t,n) for u in row]
    a,b,c,d=t
    z=3*(3*(a*d-b*c)+n*(b+c-a-d))
    return 2*(3*n-2)*z*z-18*(3*n-2)*sum(v**3 for v in x)-9*n*(2*n-1)*sum(v*v for v in x)+12*n**3
def boxes(K):
    # coefficients for selecting any subset with specified source and destination counts
    z={(0,)*6:1}
    for p,x in enumerate(K):
        i,j=divmod(p,3)
        d=defaultdict(int)
        for st,w in z.items():
            for v in range(x+1):
                t=list(st);t[i]+=v;t[j+3]+=v
                d[tuple(t)]+=w*comb(x,v)
        z=d
    return z
def symcheck(n):
    ix,A,uni,f,circ,ep=geom(n)
    y=A.tolist()
    ts=[(a,b,c,d) for a,b,_,c,d,*k in y]
    ix0={t:i for i,t in enumerate(ts)}
    m=((n//3,)*3,)*3
    B={}
    W=[];P=np.zeros((len(ix),)*2,dtype=np.float64)
    eig=np.array([D0(t,n) for t in ts],dtype=float)
    den=2*n*n*(3*n-2)
    norm2=0
    for i,t in enumerate(ts):
        st=lawkernel(t,n,m)
        x=D0(t,n)
        assert 9*(n-1)**2*sum(D0(v,n)*a for v,a in st.items())==x*2*fac(n)**3
        for v,a in st.items():P[i,ix0[v]]=a/fac(n)**3
        w=fac(n)**6//math.prod(fac(u) for u in y[i])
        W.append(x*w)
        norm2+=w*x*x
        z=boxes(y[i])
        for key,p in z.items():
            if sum(key)>3*n: continue # complements give all other binary data
            if key not in B:B[key]=np.zeros(len(ix),dtype=int)
            B[key][i]=p
    assert sum(W)==0
    assert all(sum(W[int(i)]*int(v[i]) for i in np.flatnonzero(v))==0 for v in B.values())
    B=np.array(list(B.values()),float)*np.sqrt(uni)
    B/=np.linalg.norm(B,axis=1)[:,None]
    Q=null_space(B,rcond=1e-9)
    assert null_space(B,rcond=1e-11).shape==Q.shape
    x=np.sqrt(uni)*eig
    x/=np.linalg.norm(x)
    U=Q@null_space((x@Q)[None,:])
    R=P*np.sqrt(uni[:,None]/uni[None,:])
    err=np.linalg.norm(R-R.T)
    S=U.T@R@U
    defect=np.linalg.norm(U@S-R@U)
    s=np.linalg.eigvalsh(S);idx=np.argmax(abs(s))
    ell=2/(9*(n-1)**2)
    assert max(err,defect)<1e-9
    return dict(n=n,states=len(ts),binary_constraints=len(B),invisible=Q.shape[1],
       eigenvalue=ell,eigenexact=True,all_binary_exact=True,
       variance_exact=str(F(norm2,fac(3*n)*den*den)),competitor_signed=s[idx],
       competitor_relative=abs(s[idx])/ell,rev_err=err,invar_err=defect)
def other(n,q,g):
    # q=1/5,4/5; integer mass denominator 150 per independent tile
    r=int(round(q*5));h=25 if g==1 else r*r
    d={(0,)*4:1}
    for i in range(n):
        e=Counter()
        for j,v in enumerate(D[:,:2,:2].reshape(6,4).tolist()):
            w=(25+20*r+h if j==i%3 else 25-10*r+h) if j<3 else 25-h
            for x,a in d.items():e[tuple(a0+b0 for a0,b0 in zip(x,v))]+=a*w
        d=dict(e)
    assert sum(d.values())==150**n
    f=Counter()
    for t,a in d.items():
        for v,w in lawkernel(t,n,((n//3,)*3,)*3).items():
            f[v]+=w*a
    den=150**n*fac(n)**3
    assert sum(f.values())==den
    return f,den
def check_other():
    n=6;ix,A,*_=geom(n);groups,rev=compress(n,A);err=[]
    for q in (.2,.8):
        p0,den=other(n,q,0);p1,_=other(n,q,1)
        delta=fourier(q,1,n).flat[ix]-fourier(q,0,n).flat[ix]
        y=step(n,groups,ix,rev,[delta],[True])[0][0]
        got=np.array([(p1[(i,j,k,l)]-p0[(i,j,k,l)])/den for i,j,_,k,l,*z in A.tolist()])
        err.append(abs(y-got).sum())
    assert max(err)<1e-12
    return err
if __name__=='__main__':
    report('eigen.json',dict(cases=[symcheck(n) for n in (3,6)],off_calibrated_check=check_other()))
