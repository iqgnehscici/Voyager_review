"""T21B. Independent directed programs with frozen gates. Exact first two moments vs MC."""
from tricolor import *
import tricolor
from scipy.linalg import expm
from scipy.sparse import csr_matrix
tricolor.OUT=Path('results/mixclock')
L=16384
def analyze(n,a):
    seed=[53202,n]+([a] if a else [])
    sched=np.random.default_rng(seed);rng=np.random.default_rng([53203,n,a])
    x=np.sin(2*pi*np.arange(n)/n)
    x-=x.mean()
    x/=np.linalg.norm(x)
    u=np.repeat([1.,-1.,0.],n//3)
    u/=np.linalg.norm(u)
    vals=np.tile(u,(L,1));mean=u.copy();M=np.outer(u,u)
    for d in [3,4,3,4]:
        cnt=n if not a else 3*n//4
        groups=sched.permutation(cnt)[:(cnt//d)*d].reshape(-1,d)
        T=np.eye(n);noise=np.zeros((n,n))
        Y=np.eye(d);C=np.roll(Y,1,axis=0)
        for I in groups:
            p=np.exp(sched.uniform(log(.1),log(5.)))
            S=expm(p*(C-Y)+.1*(C.T-Y))
            ii=np.ix_(I,I);A=M[ii]
            T[ii]=S
            P=np.kron(C,C);K=expm(p*(P-np.eye(d*d))+.1*(P.T-np.eye(d*d)))
            noise[ii]=(K@A.ravel()).reshape(d,d)-S@A@S.T
            step=(rng.poisson(p,L)-rng.poisson(.1,L))%d
            vals[:,I]=np.take_along_axis(vals[:,I],(np.arange(d)[None,:]-step[:,None])%d,axis=1)
        B=csr_matrix(T)
        mean=B@mean
        M=(B@(B@M).T).T+noise
        assert np.linalg.norm(M-M.T)<1e-9 and abs(np.trace(M)-1)<1e-10
    f=sqrt(n)*(vals@x)
    mu=sqrt(n)*(mean@x)
    v=n*x@M@x-mu**2
    assert v>0
    z=f-mu
    z0=norm.ppf(1-.01/32)
    out=[];cf=[]
    for obs,target,name in [(f,mu,'mean'),(z*z,v,'variance')]:
        e=eber(obs)
        w=(obs.mean()-target)/e
        out.append(dict(N=n,frozen=a,quantity=name,exact=target,estimate=obs.mean(),SE=e,
                 lower=obs.mean()-z0*e,upper=obs.mean()+z0*e,z=w,cover=bool(abs(w)<=z0)))
    tau=sqrt(2*log(2*48/.01)/L)
    for h in [.5,1.,2.]:
        e=np.exp(1j*h*z).mean()
        g=exp(-.5*h*h*v)
        cf.append(dict(N=n,frozen=a,freq=h,re=e.real,im=e.imag,exact_gauss=g,
                      discrepancy=abs(e-g),halfwidth=tau,dist_lower=max(0.,abs(e-g)-sqrt(2)*tau),
                      dist_upper=abs(e-g)+sqrt(2)*tau,finite=bool(abs(e-g)<.06) if n==768 else ''))
    return out,cf
def main():
    x=[];y=[]
    for n in [12,48,192,768]:
        for g in (0,1):
            a,b=analyze(n,g)
            x+=a;y+=b
    write('cf_moments.csv',x);write('cf_observables.csv',y)
    report('cf.json',dict(normal=sum(a['cover'] for a in x),moment_tests=len(x),
        halfwidth=y[0]['halfwidth'],largest_z=max(abs(a['z']) for a in x),
        discrepancy=[max(a['discrepancy'] for a in y if a['N']==q) for q in [12,48,192,768]],
        final=sum(a['finite']==True for a in y)))
if __name__=='__main__':main()
