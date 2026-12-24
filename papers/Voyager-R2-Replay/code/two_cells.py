"""T27a. Exact finite-sum likelihood for a two-cell split, with MC product errors."""
import numpy as np
from math import comb,sqrt,log
from scipy.fft import rfft2,irfft2
from scipy.special import ndtr
from gridlaw import geom,fourier
from near_law import oracle_check,distances
import tricolor as tc
from tuned_moments import BASE
tc.OUT=BASE

def split(n,m):
    # Sample m items from n with three fixed color counts.
    side=n+1
    key=np.zeros((side,side),np.int32)
    coords=np.array([(a,b,n-a-b) for a in range(side) for b in range(side-a)])
    key[tuple(coords[:,:2].T)]=np.arange(len(coords))
    probs=np.zeros((len(coords),side,side))
    norm=comb(n,m)
    for i,(x,y,z) in enumerate(coords):
        for a in range(max(0,m-y-z),min(m,x)+1):
            for b in range(max(0,m-a-z),min(m-a,y)+1):
                probs[i,a,b]=comb(x,a)*comb(y,b)*comb(z,m-a-b)/norm
    assert np.max(abs(probs.sum((1,2))-1))<1e-12
    return key,rfft2(probs,axes=(-2,-1),workers=1).reshape((len(coords),-1))
def simulate(n,r,g,p,q,info):
    a=np.maximum(0,p);b=np.maximum(0,q)
    a=a/a.sum();b=b/b.sum()
    # Events assigned less than 1e-200 to a single arm have the corresponding limiting sign.
    ratio=np.log(np.maximum(1.e-200,b))-np.log(np.maximum(1.e-200,a))
    for L in (16,64,256,1024):
        ans=[]
        for i,prob in enumerate([a,b]):
            rng=np.random.default_rng([271464,n,r,round(2*g),L,i])
            cdf=np.cumsum(prob);cdf/=cdf[-1]
            calls=0.
            for h in range(16):
                z=ratio[np.searchsorted(cdf,rng.random((256,L)),side='right')].sum(1)
                calls+=np.sum(z>1e-10)+.5*np.sum(abs(z)<=1e-10)
            ans.append(calls/4096)
        obs=(ans[0]+1-ans[1])/2
        half=sqrt(log(40)/(4*4096))
        yield dict(n=n,r=r,g=g,L=L,trials_per_arm=4096,alarm=ans[0],power=ans[1],
                    Pe=obs,lo=max(0.,obs-half),hi=min(1.,obs+half),
                    limit=ndtr(-sqrt(L*info)/(2*n)))
def calculate(n,r):
    ix,A,uni,f,circ,ep=geom(n)
    det=f[:,0]*f[:,3]-f[:,1]*f[:,2]
    p=np.empty((len(A),4));p[:,0]=uni
    side=n+1
    h=n//2+r;gpair=(0.,.5,1.)
    for j,g in enumerate(gpair):p[:,j+1]=fourier(tc.Q0,g,n).flat[ix].copy()
    key,one=split(n,h)
    other=one if not r else split(n,n-h)[1]
    first=A[:,0]*side+A[:,1]
    subsets=[];dt=[];mul=[];off=ep
    # A source reflection simultaneously interchanges the last two output rows
    # (and the two old rows). Thus the orbit has identical decision laws, det included.
    # At n=6 enumerate all ordered rows as an additional normalization check.
    for k in np.unique(first):
        a,b=divmod(int(k),side);c=n-a-b
        if n>6 and not a<=b<=c:continue
        weight=1 if n==6 or a==c else 3 if a==b or b==c else 6
        sl=slice(*np.searchsorted(first,[k,k+1]))
        x,y=A[sl,3:5].T
        i,j=key[x,y],key[tuple(A[sl,6:8].T)]
        z=np.zeros((4,one.shape[1]),complex)
        for h0 in range(0,len(i),128):
            l=slice(h0,h0+128)
            z+=p[sl][l].T@(one[i[l]]*other[j[l]])
        vals=irfft2(z.reshape(4,side,side//2+1),s=(side,side),workers=1)
        subsets.append(weight*vals[:,x,y].copy())
        vals[:,x,y]=0.
        off+=weight*abs(vals).sum()
        dt.append(np.array([det[sl],weight*uni[sl]]))
        mul.append(len(i)*weight)
    assert sum(mul)==len(A)
    Q=np.concatenate(subsets,axis=1)
    t,stat=np.concatenate(dt,axis=1)
    st=abs(Q[0]-stat).sum()
    err=0
    if n==6:
        M=((n,0,0),(0,h,n-h),(0,n-h,h))
        err=max(oracle_check(n,z,A,M,g) for z,g in zip(Q[1:],gpair))
    out=[];s=[]
    for z,g in zip(Q[2:],gpair[1:]):
        d=z-Q[1]
        stats=distances(Q[1],d)
        rho=tc.params(tc.Q0,g)[1]
        target=8*r*r*rho**2+.75*rho**4
        a=8*n*n*stats['H2']
        de=t@d
        assert abs(de-4*r*rho/n)<1e-9
        assert max(err,off,st,stats['negative'],stats['mass'])<1e-8
        out.append(dict(n=n,r=r,g=g,rho=rho,oracle=err if n==6 else '',stationary=st,off=off,d=de,
                         pred_d=4*r*rho/n,scaled=a,target=target,rel=abs(a/target-1),**stats))
        if n<=24 and n!=18:s.extend(simulate(n,r,g,Q[1],z,target))
    return out,s
def main():
    tc.OUT.mkdir(exist_ok=True,parents=True)
    data=[];trials=[]
    for n in range(6,61,6):
        for r in (0,1):
            m,t=calculate(n,r)
            print('done',n,r,flush=True)
            data.extend(m);trials.extend(t)
        geom.cache_clear()
        tc.write('split.csv',data);tc.write('launches.csv',trials)
    end=[]
    for g in (.5,1.):
        a,b=[x for x in data if x['n']==60 and x['g']==g]
        stable=max(a['diagnostic'],b['diagnostic'])<.05
        end.append(dict(g=g,ratio=b['H2']/a['H2'],gain_pass=bool(stable and b['H2']>5*a['H2']),
                  rel=[x['rel'] for x in (a,b)],stable=bool(stable),accepted=[bool(stable and x['rel']<=.15) for x in (a,b)]))
    tc.report('split.json',dict(n60=end,launches=len(trials),max_diagnostic=max(x['diagnostic'] for x in data)))
if __name__=='__main__':main()

