"""T23 B/C. Unknown but fixed pairwise calendars and the two projected planes.
MC frequencies, not estimates of an optimum across nulls.
"""
from tricolor import *
import tricolor,math,time
from scipy.linalg import helmert
from scipy.stats import binom
from sparse_score import hsample
tricolor.OUT=Path('results/repeats')
C=np.kron(helmert(3),helmert(3)).T
# Q=(x11+x22,x21−x12,x11−x22,x21+x12)/sqrt(2), in conformal-first order
B=np.array([[1,0,0,1],[0,-1,1,0],[1,0,0,-1],[0,1,1,0]]).T/sqrt(2)
Map=C@B
names=['swap','turn','fast_swap','fast_turn','slow_swap','slow_turn','one_swap','one_turn','uniform','target','single','idle','four','redraw','g.25','g.5','g.9','g.95','noise+','noise-','random_fixed']
def null(law):return law in (0,2,4,6,8,9,10,11,12,20)
def pulse(m,n,rho,rng,q=Q0):
    # relative g computed from specified partial pulse
    g=1-log(q*q+rho*(1-q*q))/(2*log(q))
    return batch_counts(m,n,q,g,rng)
def proj(X,n):
    # subtract exact deterministic centering first to avoid cancellation for tiny U,V
    return ((X.reshape((-1,9))-n/3)@Map)*sqrt(3/n)
def powers2(y):
    return np.stack([(y[...,:2]**2).sum(-1),(y[...,2:]**2).sum(-1)],axis=-1)
def primitive(t):
    a,b=divmod(t,2)
    u=np.array([0,0,-1]);v=u.copy()
    u[a]=v[b]=1
    return np.outer(u,v)
prim=np.stack([primitive(t) for t in range(4)])
def generate(n,case,L,e,rng):
    m=L*e
    if case<=5 or case>=14 and case<=19:
        q=[Q0,.2,.8][case//2] if case<=5 else Q0
        g=case%2 if case<=5 else [.25,.5,.9,.95,0.,0.][case-14]
        K=batch_counts(m,n,q,g,rng)
    elif case in (6,7,13):
        if case!=13:
            R=rng.multinomial(n,law(Q0,case%2),size=m)
        else:
            choose=rng.binomial(1,.5,size=m)
            R=np.zeros((m,6),dtype=int)
            for i,q in enumerate([.2,.8]):
                R[choose==i]=rng.multinomial(n,law(q,0),size=int((choose==i).sum()))
        K=(R@D.reshape((6,9))).reshape((-1,3,3))
    elif case==8:
        x=np.full((m,3),n,dtype=int)
        y=hsample(x,n,rng);z=hsample(x-y,n,rng)
        K=np.stack([y,z,x-y-z],axis=1)
    elif case in [9,20,10,11]:
        J=math.ceil(sqrt(n));d=n//(3*J)
        p=1-.75**d
        if case in (10,11):J=1;p=.25 if case==10 else 0.
        a=np.repeat(rng.integers(4,size=e),L) if case==20 else np.zeros(m,dtype=int)
        y=rng.binomial(J,p,size=m)
        K=n//3+y[:,None,None]*prim[a]
    elif case==12:
        K=n//3+np.einsum('ij,jkl->ikl',rng.binomial(n//24,.25,size=(m,4)),prim)
    else:raise ValueError(case)
    assert (K.sum(1)==n).all() and (K.sum(2)==n).all() and np.min(K)>=0
    z=proj(K,n)
    if n<50 and L==2:assert np.max(abs(powers2(z)-powers(K,n)))<1e-9
    return z.reshape((e,L,4))
def wilson(k,l,z=norm.ppf(.975)):
    p=k/l;c=(p+.5*z*z/l)/(1+z*z/l)
    d=z*sqrt(p*(1-p)/l+z*z/(4*l*l))/(1+z*z/l)
    return [max(0.,c-d),min(1.,c+d)]
def ci(a,key=''):
    s=int(a.sum())
    return {key+'rate':s/len(a),key+'lo':wilson(s,len(a))[0],key+'hi':wilson(s,len(a))[1]}
def cent(z,k,N):
    # Studentized determinant with finite population correction
    gamma=(N-k)/(k*(N-1))
    mu=z.mean(1,keepdims=True)
    w=z-mu
    v=powers2(w);d=(v[:,:,0]-v[:,:,1])*.5
    a=powers2(mu[:,0,:])
    e=d.mean(1)+.5*gamma*(a[:,0]-a[:,1])
    if gamma:
        d+=gamma*np.sum(mu*w*np.array([1.,1.,-1.,-1.]),axis=2)
    L=z.shape[1]
    return sqrt(L)*e/np.maximum(d.std(1),L**(-1/8))
def e_test(n,z):
    bound=1.25;c=7+27/(n*bound)
    q=.5*powers2(z[:,::2]-z[:,1::2])
    a=np.log(.5+.5*q[:,:,0]/bound).sum(1)
    b=np.maximum(0.,1-q[:,:,1]/(c*bound))
    with np.errstate(divide='ignore'):
        d=(2*np.log(b)-log1pm(-1./c)).sum(1)
    return np.minimum(a,d)>=log(20)
def log1pm(x):return np.log1p(x)
def two(n,case):
    rng=np.random.default_rng([53232,n,case]);m=16384
    z=generate(n,case,2,m,rng)
    u,v=(.5*powers2(z[:,0]-z[:,1])).T
    b=(u>=.25-1e-11)&(v<=.0005+1e-11)
    s=(u>=n**(-1/48))&(v<=n**(-1/16))
    k=(u>=.25-1e-11)&(v<1.e-16)
    p=exp(-.25/(4*params([Q0,.2,.8][case//2],1.)[0])) if case in (1,3,5) else ''
    return dict(n=n,id=case,law=names[case],swap_null=null(case),m=m,**ci(b),
        **ci(s,'moving_'),**ci(k,'lattice_'),mean_u=u.mean(),mean_v=v.mean(),
        pred=p,deviation=abs(b.mean()-p) if p!='' else '')
def compare(n,case,noise):
    rng=np.random.default_rng([53233,n,case,noise])
    L=128;m=4096
    e=[];s=[]
    for _ in range(16):
        z=generate(n,case,L,m//16,rng)
        if case in (18,19):
            z[:,:,(case-18)*2:(case-17)*2]+=rng.standard_normal((m//16,L,2))
        elif noise:z+=.15*rng.standard_normal(z.shape)
        e.append(e_test(n,z))
        s.append(cent(z,3*n,3*n)>1.6448536)
    e=np.concatenate(e);s=np.concatenate(s)
    return dict(n=n,id=case,law=names[case],sigma=.15*noise,swap_null=null(case),L=L,m=m,
        **ci(e,'e_'),**ci(s,'normal_'),nulltail=binom.sf(int(e.sum())-1,m,.05) if null(case) else '')
def main():
    start=time.monotonic()
    rows=[two(n,l) for n in (12,48,192,768) for l in list(range(14))+[20]]
    write('two.csv',rows)
    e=[x['deviation'] for x in rows if x['n']==768 and x['pred']!='']
    a=[]
    for n in (12,48,192):
        for l in range(21):
            for u in ([0] if l in [18,19] else [0,1]):
                a.append(compare(n,l,u))
        print('finite',n,round(time.monotonic()-start),flush=True)
        write('finite.csv',a)
    good=[x for x in a if x['swap_null']]
    power=[x['e_rate'] for x in a if x['id'] in [1,17] and x['sigma']>0 and x['n']==192]
    report('repeats.json',dict(two=len(rows),pred_deviations=e,
        max_swap_fixed=max(x['rate'] for x in rows if x['swap_null']),
        max_swap_shrink=max(x['moving_rate'] for x in rows if x['swap_null']),
        max_swap_lattice=max(x['lattice_rate'] for x in rows if x['swap_null']),
        finite=len(a),nulls=len(good),flags=sum(x['nulltail']<.01/len(good) for x in good),
        max_enull=max(x['e_rate'] for x in good),max_normal_null=max(x['normal_rate'] for x in good),
        power=power,practical=sum(x>=.80 for x in power)))
if __name__=='__main__':main()
