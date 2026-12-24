"""T25. Preserve one detector. Average over multivariate hypergeometric splits of two rows."""
import time, math
import tricolor as tc
import restore_exact as exact
from gridlaw import geom,fourier
from scipy.fft import rfft2,irfft2
import numpy as np
from math import comb
tc.OUT=tc.Path('results/singular')
def oracle(n,g):
    m=((n,0,0),(0,n//2,n//2),(0,n//2,n//2))
    p,den=exact.pulse(n,g)
    b=exact.flow(p,n,m)
    den*=exact.fact(n)**3
    return {k:exact.evaluate(v,den) for k,v in b.items()}
def hyper(n):
    side=n+1
    key=np.zeros((side,side),np.int32)
    coords=np.array([(a,b,n-a-b) for a in range(side) for b in range(side-a)])
    key[tuple(coords[:,:2].T)]=np.arange(len(coords))
    probs=np.zeros((len(coords),side,side))
    norm=comb(n,n//2)
    for i,(x,y,z) in enumerate(coords):
        for a in range(max(0,n//2-y-z),min(n//2,x)+1):
            for b in range(max(0,n//2-a-z),min(n//2-a,y)+1):
                probs[i,a,b]=comb(x,a)*comb(y,b)*comb(z,n//2-a-b)/norm
    assert np.max(abs(probs.sum((1,2))-1))<1e-12
    return key,rfft2(probs,axes=(-2,-1),workers=1).reshape((len(coords),-1))
def check(n):
    ix,A,uni,f,circ,ep=geom(n)
    d=(f[:,0]*f[:,3]-f[:,1]*f[:,2])**2
    side=n+1
    gs=(0,.5,1)
    p=np.empty((len(A),4))
    p[:,0]=uni
    inp=ep
    cases=[oracle(n,g) for g in gs] if n==6 else []
    for k,g in enumerate(gs):
        arr=fourier(tc.Q0,g,n)
        y=arr.flat[ix].copy()
        p[:,k+1]=y
        arr.flat[ix]=0.
        inp=max(inp,abs(arr).sum() +abs(y.sum()-1) +np.maximum(-y,0.).sum())
        del arr,y
    key,con=hyper(n)
    r0=A[:,0]*side+A[:,1]
    tv=np.zeros(2); mass=np.zeros(4); neg=mass.copy();off=mass.copy()
    moment=tv.copy()
    err=np.zeros(3);stat=0.;nt=0
    for a in range(n//3+1):
        for b in range(a,(n-a)//2+1):
            c=n-a-b
            mult=1 if a==c else 3 if a==b or b==c else 6
            z=side*a+b
            lo=np.searchsorted(r0,z)
            hi=np.searchsorted(r0,z,side='right')
            sl=slice(lo,hi)
            r,t=A[sl,3:5].T
            e,h=A[sl,6:8].T
            x=key[r,t];y=key[e,h]
            # Chunk the products for small memory. Sum before Fourier inversion.
            q=np.zeros((4,con.shape[1]),complex)
            for l in range(0,len(x),128):
                w=slice(l,l+128)
                q+=p[sl][w].T@(con[x[w]]*con[y[w]])
            out=irfft2(q.reshape(4,side,side//2+1),s=(side,side),workers=1)
            m=out[:,r,t]
            out[:,r,t]=0.
            nt+=mult*len(x)
            mass+=mult*m.sum(1)
            neg+=mult*np.maximum(-m,0.).sum(1)
            off+=mult*abs(out).sum((1,2))
            stat+=mult*abs(m[0]-uni[sl]).sum()
            diff=m[2:]-m[1]
            tv+=mult*.5*abs(diff).sum(1)
            moment+=mult*diff@d[sl]
            if cases:
                # Direct oracle across every orbit member, checking multiplicity too.
                for j,dist in enumerate(cases):
                    for i,(w,v) in enumerate(zip(r,t)):
                        rows=exact.rows((a,b,int(w),int(v)),n)
                        keys={(a1,a2,b1,b2) for (a1,b1,_),(a2,b2,_),_ in tc.it.permutations(zip(*rows))}
                        # Equal t entries need orbit averaging or canonical row sorting.
                        err[j]+=mult*abs(m[j+1,i]-dist.get((a,b,int(w),int(v)),0.))
                        assert max(abs(dist.get(k,0.)-m[j+1,i]) for k in keys)<1e-10
    assert nt==len(A)
    rows=[]
    for j,g in enumerate(gs[1:]):
        rho=tc.params(tc.Q0,g)[1]
        pred=-3*(rho**2+(rho-rho**2)/n)/(n-1)
        limit=math.sqrt(math.pi/2)/(2*math.e)
        rows.append(dict(n=n,g=g,rho=rho,tables=nt,tv=tv[j],nTV=n*tv[j],limit=rho*rho*limit,
                norm=n*tv[j]/rho**2,err=abs(n*tv[j]-rho*rho*limit),
                normerr=abs(n*tv[j]/rho**2-limit),moment=moment[j],pred=pred,
                relerr=abs(moment[j]/pred-1),pulse=inp,mass=max(abs(mass-1)),negative=max(neg),
                outside=max(off),stationary=stat,oracle=max(err) if cases else ''))
    return rows
if __name__=='__main__':
    rows=[]
    start=time.monotonic()
    for n in range(6,61,6):
        rows+=check(n)
        print(n,round(time.monotonic()-start,2),[r['norm'] for r in rows[-2:]],rows[-1]['relerr'],flush=True)
    tc.write('keep.csv',rows)
    checks={k:max(r[k] for r in rows if r[k]!='') for k in ('pulse','mass','negative','outside','stationary','oracle','relerr')}
    tc.report('keep.json',dict(maxerror=checks,checked=all(v<=(1e-5 if k=='relerr' else 1e-8) for k,v in checks.items()),
              n60=[float(r['normerr']) for r in rows[-2:]],pass60=all(r['normerr']<=.02 for r in rows[-2:])))

