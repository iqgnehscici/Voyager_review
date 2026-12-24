"""T21A. Directed gates, preserving a finite centered pair identity.
A program is a list of (duration, gates); a gate is (site cycle, rate)."""
import tricolor
from tricolor import *
from scipy.linalg import expm,helmert,svdvals
from functools import lru_cache
tricolor.OUT=Path('results/mixclock')
C=(1-2/sqrt(5))/2
def matrix(n,cycle):
    j=np.arange(n);j[list(cycle)]=np.roll(cycle,-1)
    return np.eye(n)[:,j],j
@lru_cache(maxsize=8)
def pairs(n,k):
    u=list(it.combinations(range(n),k))
    return np.array(u),{x:i for i,x in enumerate(u)}
def Hodge(n):
    _,pos=pairs(n,2)
    T,_=pairs(n,3)
    J=np.zeros((len(T),len(pos)))
    for i,(a,b,c) in enumerate(T):
        for w,k in zip((1,-1,1),((b,c),(a,c),(a,b))):J[i,pos[k]]=w/sqrt(n)
    return J
def D2(n):
    h=helmert(n)
    X,_=pairs(n,2);Y,_=pairs(n-1,2)
    i,j=X.T;a,b=Y.T
    return h[a[None,:],i[:,None]]*h[b[None,:],j[:,None]]-h[b[None,:],i[:,None]]*h[a[None,:],j[:,None]]
def op(n,gates,time):
    T1=np.zeros((n,n));F=np.zeros((n*n,n*n))
    P={}
    for k in (2,3):
        X,_=pairs(n,k)
        P[k]=np.zeros((len(X),len(X)));P[-k]=P[k].copy()
    for cyc,w in gates:
        m,t=matrix(n,cyc)
        T1+=w*(m-np.eye(n))
        F+=w*(np.kron(m,m)-np.eye(n*n))
        for k in (2,3):
            X,Y=pairs(n,k);l=len(X)
            z=t[X]
            e=sum(z[:,i]>z[:,j] for i,j in it.combinations(range(k),2))
            ids=[Y[a] for a in map(tuple,np.sort(z,axis=1))]
            j=np.arange(l)
            for sign in (1,-1):
                M=P[sign*k]
                M[ids,j]+=w*(sign**e)
                M[j,j]-=w
    G={1:T1,4:F,**P}
    return G,{k:expm(time*A) for k,A in G.items()}
def cat(A,B):return {k:B[k]@A[k] for k in A}
def centered(A):return svdvals(A-1./len(A))[0]
def interval(F,E,J):
    q=max(centered(F[2]),centered(F[3]))
    w=(1-q*q)/2
    r=svdvals(E.T@F[-2]@E)[0]
    return (q,w,r,np.linalg.norm(J@F[-2]-F[-3]@J),
      max(np.max(abs(F[-j])-F[j]) for j in (2,3)),r*r-(1-2*C*w),centered(F[1])-q)
def contrasts(n):
    t=np.arange(n)
    f=np.sin(2*pi*t/n);g=np.sign(t-(n-1)/2)
    X=np.array([f,g]);X-=X.mean(1,keepdims=True)
    return X/np.linalg.norm(X,axis=1)[:,None]
def split(X,Y,n):
    f,g=contrasts(n);a,b=g,np.roll(f,1)
    Z=cat(X,Y)
    def cov(M,G,l,r):
        m=M@l;v=M@r
        return (G@np.outer(l,r).ravel()).reshape(n,n)-np.outer(m,v),m,v
    J,_,_=cov(Z[1],Z[4],f,g)
    K,h,i=cov(X[1],X[4],f,g)
    L,r,s=cov(Y[1].T,Y[4].T,a,b)
    return n*abs(a@J@b-((K*L).sum()+h@L@i+r@K@s))
def directed(n,r):
    rng=np.random.default_rng([53201,n,r])
    g1=[([i,(i+1)%n],np.exp(rng.uniform(np.log(.05),np.log(2)))) for i in range(n)]
    for j in range(n):
        x=rng.choice(n,size=3,replace=False)
        g1.extend([(x,.5),(x[::-1],.1)])
    g2=[([i,i+1],1.) for i in range(0,n if n%2==0 else n-3,2)]
    if n%2:g2.append(([n-3,n-2,n-1],1.))
    g3=[(rng.choice(n,size=rng.integers(3,5),replace=False),1.) for i in range(n)]
    return [op(n,g,t)[1] for g,t in zip((g1,g2,g3),(.7,1.2,.9))]
def static(n,g):
    gates=[]
    for i in range(n-2):
        tri=[i,i+1,i+2]
        for ab in it.combinations(tri,2):gates.append((ab,1-g))
        if g>0:gates.extend([(tri,g),(tri[::-1],g)])
    return op(n,gates,.7)
def main():
    allcases=[];auton=[];alt=[]
    for n in (4,5,6,7,8,9,10,12):
        E=D2(n);J=Hodge(n)
        I=np.eye(E.shape[1])
        iso=max(np.linalg.norm(E.T@E-I),np.linalg.norm(E.T@J.T@J@E-I))
        for r in range(6):
            x,y,z=directed(n,r);xy=cat(x,y);yz=cat(y,z);xyz=cat(xy,z)
            a=np.array([interval(u,E,J) for u in (x,y,z,xy,yz,xyz)])
            w=a[:,1];d=max(w[-1],w[:3].sum(),w[3]+w[2],w[4]+w[0])
            err=max(split(xy,z,n),split(x,yz,n))
            allcases.append(dict(N=n,rep=r,d=d,area=a[-1,2],bound=exp(-C*d),
               iso=iso,split=err,J=a[:,3].max(),unsigned=a[:,4].max(),
               contraction=max(a[:,5].max(),a[:,6].max(),a[-1,2]-exp(-C*d),
                centered(xyz[1])-exp(-d)),composition=max(np.max(abs(xyz[k]-cat(x,yz)[k])) for k in xyz)))
        ref,_=static(n,0);L,P=static(n,.75)
        gaps=[np.linalg.eigvalsh(-L[k])[1] for k in (1,2,3)]
        delta=max(np.max(abs(L[k]-ref[k])) for k in (1,2,3))
        err=max(abs(centered(P[k])-exp(-.7*gaps[0])) for k in (1,2,3))
        gam=np.linalg.eigvalsh(-E.T@L[-2]@E)[0]
        auton.append(dict(N=n,site=gaps[0],q_error=err,unsigned=delta,
                      gap_discrepancy=np.ptp(gaps),area_gap=gam,ratio=gam/gaps[0]))
        if n in [6,8,10,12]:
            m,p=[op(n,[([(j+i)%n,(j+i+1)%n],1.) for j in range(0,n,2)],1.)[1] for i in (0,1)]
            d0=max(abs(interval(u,E,J)[0]-1) for u in (m,p))
            v=cat(m,p);q,w,*_=interval(v,E,J)
            for t in (1,2,4,8,16):
                U={k:np.linalg.matrix_power(v[k],t) for k in v}
                q1,_,A,*_=interval(U,E,J)
                alt.append(dict(N=n,t=t,phase_error=d0,q_pair=q,lower=t*w,
                            site=centered(U[1]),q_all=q1,area=A,cert=exp(-C*t*w)))
    write('directed.csv',allcases);write('static.csv',auton);write('switch.csv',alt)
    worst=max(r[k] for r in allcases for k in ['iso','split','J','unsigned','contraction','composition'])
    worst2=max(r[k] for r in auton for k in ['q_error','unsigned','gap_discrepancy'])
    sw=max(x['q_pair'] for x in alt)
    report('algebra.json',dict(cases=[len(allcases),len(auton),len(alt)],worst=worst,worst_static=worst2,
                         max_q=sw,min_d=min(r['d'] for r in allcases),max_d=max(r['d'] for r in allcases)))
    assert worst<=1e-9 and worst2<=2e-9 and sw<1-1e-9 and max(r['phase_error'] for r in alt)<1e-9
if __name__=='__main__':main()
