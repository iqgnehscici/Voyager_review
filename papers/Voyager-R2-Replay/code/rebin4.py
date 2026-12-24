"""T19A3. Passive intersections, four-port kernels, and same-cell remeasurement."""
from tricolor import *
from mixed_four import S4,make,trans,composite,F,image,measurements
from sparse_score import hsample
import sympy as sy
from sympy.matrices.normalforms import hermite_normal_form
V=np.eye(4,dtype=int)[np.asarray(S4)].transpose(0,2,1)
Agen=tuple(make())
C=np.eye(4)-.25
R=32768
BINS=[(0,1,2,3),(0,1,2,2),(0,1,2,1)]
def partitions(b=(0,)):
    if len(b)==4:yield b
    else:
        for t in range(max(b)+2):yield from partitions(b+(t,))
def prob(a):return np.array([float(a[p]) for p in S4])
def table_contrasts():
    f,g=Agen
    P=np.kron(C,C)
    X=V.reshape((24,16))
    cov=3*(X.T*prob(g))@X
    delta=P@cov@P-P
    lam,W=np.linalg.eigh(delta)
    assert np.allclose(lam,[-.5,-.5]+[0]*12+[.5,.5])
    h=np.eye(4)
    a,b=h[1]-h[2],h[1]-h[3]
    proj=np.kron(C-np.outer(b,b)/2,C-np.outer(a,a)/2)
    assert np.allclose(4*(delta@delta),proj)
    return W[:,-2:],W[:,:2]
def algebra():
    f,g=Agen;data=[]
    for h in (f,g):
        M=np.array([v[:3,:3].ravel() for v,p in zip(V,S4) if h[p]],int)
        Z=hermite_normal_form(sy.Matrix((M[1:]-M[0]).T))
        assert Z==sy.eye(9)
        print('lattice',len(M),Z.det())
    # exact nullspace dimension under binary uniformity and left-right fair symmetries
    rows=[]
    for p in S4:
        for u in (composite(p,trans(1,2)),composite(trans(1,3),p)):
            rows.append([int(x==p)-int(x==u) for x in S4])
    for j in range(5):
        for y,x in it.product(it.combinations(range(4),j),repeat=2):
            rows.append([int(tuple(sorted(p[i] for i in y))==x) for p in S4])
    assert sy.Matrix(rows).rank()==23
    # measurement normalized bin readout, directly by atoms and determinant algebra
    O=sy.eye(4)*sy.Rational(3,4)+sy.ones(4,4)/16
    for b in partitions():
        d=1+max(b);Y=sy.Matrix([[int(b[i]==j) for j in range(d)] for i in range(4)])
        proj=Y*(Y.T*Y).inv()*Y.T-sy.ones(4,4)/4
        a=measurements(g,b)[1]-measurements(f,b)[1]; z=sy.Rational(0)
        for p,v in zip(S4,V):
            Fm=proj*O*sy.Matrix(v)*proj
            z+=sy.Rational(g[p]-f[p])*(sy.trace(Fm)**2-sy.trace(Fm*Fm))/2
        assert z==sy.Rational(9,16)*a
        data.append(dict(groups=''.join(map(str,b)),d=d,Xtile=str(a),projected=str(z),
                         relative_limit=str(3*z/(d-1)) if d>1 else ''))
    assert len(data)==15
    write('mergers.csv',data)
def releases(n,arm,X1,X0):
    g=np.random.default_rng([53104,n,arm])
    m=3*n//4
    K=(g.multinomial(m,prob(Agen[arm]),size=R)@V.reshape(24,16)).reshape(R,4,4)+n//16
    centered=(K-n/4).reshape(R,16)*sqrt(4/n)
    U=((centered@X1)**2).sum(1);V0=((centered@X0)**2).sum(1)
    test=rule(np.stack([U,V0],1),.5)
    T=np.zeros_like(K)
    for j in range(4):
        a=K[:,j,:].copy()
        for i in range(3):
            x=hsample(a,n//16+m*(i==j),g)
            T[:,i,:]+=x;a-=x
        T[:,3,:]+=a
    assert np.all(T.sum(axis=1)==n) and np.all(T.sum(axis=2)==n)
    out=[]
    for b in BINS:
        M=np.eye(max(b)+1)[list(b)]
        Y=M/np.linalg.norm(M,axis=0)
        Z=Y.T@(T/n)@Y
        tr=np.trace(Z,axis1=1,axis2=2)-1
        area=.5*(tr*tr-np.einsum('mij,mji->m',Z,Z)+1)
        tau=(4*n-1)/max(b)
        out.append((area*tau,tr**2*tau))
    return np.array(out),test
if __name__=='__main__':
    algebra()
    X1,X0=table_contrasts()
    a=[];e=[]
    for n in (16,64,256):
        x,y=releases(n,0,X1,X0);w,z=releases(n,1,X1,X0)
        for j,q in enumerate((3/32,-9/128,9/64)):
            d=w[j].mean(axis=1)-x[j].mean(axis=1)
            se=np.hypot(eber(w[j],1),eber(x[j],1))
            pred=(4*n-1)/(4*n)*q
            zz=norm.ppf(1-.05/18)
            a.append(dict(n=n,bins=''.join(map(str,BINS[j])),L=R,target=pred,value=d[0],se=se[0],
                          lower=d[0]-zz*se[0],upper=d[0]+zz*se[0],
                          sign=int(np.sign(pred)*d[0]>zz*se[0]),
                          cover=int(abs(pred-d[0])<=zz*se[0]),trace=d[1],trace_se=se[1]))
        e.append(dict(n=n,L=R,limit=9/32,empirical=z.mean()-y.mean(),SE=np.hypot(eber(z),eber(y)),
                      FP=y.mean(),TP=z.mean()))
    write('rebin.csv',a);write('rebin_test.csv',e)
    print('sign,coverage',sum(q['sign'] for q in a),sum(q['cover'] for q in a))
