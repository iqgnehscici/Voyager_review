"""T19A. Enumerate the 4D lattice. No Monte Carlo. FFT convolution and an unpadded check."""
from tricolor import *
from scipy.fft import rfftn,irfftn
from scipy.linalg import helmert,expm
from functools import lru_cache
from collections import defaultdict
import math,time,sys
def tile_audit():
    alt=0.;binerr=0.
    for g in GS:
        V=np.zeros((6,6))
        for i,p in enumerate(A):
            for w,m in zip([g,g,1-g,1-g,1-g],A[1:]):
                f=np.argmax(np.all(m[p]==A,axis=1));V[f,i]+=w;V[i,i]-=w
        for q in QS:
            b=expm(-np.log(q)/3*V)[:,0]
            alt=max(alt,np.max(abs(b-law(q,g))))
            for mask in it.product([0,1],repeat=3):
                y=np.array(mask)[np.argsort(A,axis=1)]@np.array([1,2,4])
                binerr=max(binerr,max(abs(np.bincount(y,weights=b-law(q,0),minlength=8))))
    return dict(generator=alt,movie=binerr)
def direct(q,g,n):
    k={(0,)*4:1.}
    for z in range(n):
        t=defaultdict(float)
        for v,w in zip(D,law(q,g,z%3)):
            a,b,c,d=v[:2,:2].flat
            for (i,j,l,m),p in k.items():t[i+a,j+b,l+c,m+d]+=p*w
        k=t
    m=np.zeros((n+1,)*4)
    for u,x in k.items():m[u]=x
    return m
def fourier(q,g,n,d=0):
    shape=(n+1,)*4
    F=None
    for s,t in enumerate((n//3+d,n//3-d,n//3)):
        if not t:continue
        a=np.zeros(shape)
        a[tuple(D[:,:2,:2].reshape((6,4)).T)]=law(q,g,s)
        v=rfftn(a,workers=1,overwrite_x=True)
        v**=t
        if F is None:F=v
        else:F*=v
        del v,a
    m=irfftn(F,s=shape,workers=1,overwrite_x=True)
    return m
@lru_cache(maxsize=1)
def geom(n):
    # valid integer tables indexed by flattened upper left coordinates
    b,c,d=np.indices((n+1,)*3,dtype=np.int16)
    pos=[];mats=[]
    for i in range(n+1):
        j,k,l=[y[(i+b<=n)&(i+c<=n)&(c+d<=n)&(b+d<=n)&(i+b+c+d>=n)] for y in (b,c,d)]
        y=i*np.ones_like(j);p=np.stack([y,j,n-y-j,k,l,n-k-l,n-y-k,n-j-l,y+j+k+l-n],axis=1)
        mats.append(p);pos.append(((i*(n+1)+j.astype('int32'))*(n+1)+k)*(n+1)+l)
    A=np.concatenate(mats);ix=np.concatenate(pos)
    del mats,pos
    uni=np.exp(6*gammaln(n+1)-gammaln(3*n+1)-gammaln(1+A.astype(int)).sum(1))
    ep=abs(uni.sum()-1)
    # ambient Euclidean isometry of centered 3x3 tables
    C=np.kron(helmert(3),helmert(3))
    f=(A@C.T)*sqrt(3/n)
    circ=((A[:,0]==A[:,4])&(A[:,4]==A[:,8])&(A[:,1]==A[:,5])&(A[:,5]==A[:,6]))
    return ix,A,uni,f,circ,ep
def grid(n,q,gs=GS,d=0):
    ix,A,uni,f,circ,ep=geom(n)
    S=D[:3].reshape(3,9)@np.kron(helmert(3),helmert(3)).T
    M=2*(S.T@S)/3-np.eye(4)
    z=A[:,0]*(n+1)+A[:,3]; unirow=np.bincount(z,weights=uni)
    base=None;out=[];B=0.
    for g in gs:
        arr=fourier(q,g,n,d);v=arr.flat[ix].copy()
        rn=v.sum()
        e=abs(rn-1)+abs(v).sum()-rn+ep
        e=max(e,abs(arr).sum()-abs(v).sum())
        dx=0.
        if n<=12 and not d and q in QS:
            dx=abs(arr-direct(q,g,n)).sum()
        del arr
        if g==0:base=v
        u,r=params(q,g)
        mean=f.T@v;cv=(f.T*v)@f-np.outer(mean,mean)
        y=np.bincount(z,weights=v)
        if g==0:row=y
        tvs=.5*abs(base-v).sum()
        error=.5*(1-tvs)
        out.append(dict(n=n,q=q,g=g,d=d,alpha=u,rho=r,support=len(v),
             TVuniform=.5*abs(uni-v).sum(),limit_ref=isotv(u),
             TVrow=.5*abs(unirow-y).sum(),limit_row=isotv(u,2),
             TVref=tvs,limit_alt=tv(r),error=error,
             finite_dev=abs(tvs-tv(r)),binary=.5*abs(y-row).sum(),
             mass_error=e,dp=dx,meannorm=np.linalg.norm(mean),
             cov=np.max(abs(cv-u*(np.eye(4)+r*M))) if d==0 else '',
             p_circ=v[circ].sum(),p_unif_circ=uni[circ].sum(),
             tie_error=abs(2*error-tie(n,q)) if g==1 else '',
             excess=np.maximum(base[circ]-v[circ],0).sum() if g==1 else ''))
    return out
def main():
    t=time.monotonic()
    a=[];e=[];imb=[]
    for n in range(3,49,3):
        for q in QS:a+=grid(n,q)
        if n in (6,24,48):
            for q in sorted(set([j/10 for j in range(11)]+[.55,.65])-set(QS)):e+=grid(n,q,(0.,1.))
        if n in (12,24,48):
            for d in (1,math.isqrt(n)):imb+=grid(n,Q0,(0.,),d=d)
        print('finished',n,round(time.monotonic()-t,2),flush=True)
    b=sorted(a+e+imb,key=lambda row:(row['n'],row['q'],row['g'],row['d']))
    write('corner.csv',b)
    check=tile_audit()
    for k in ('mass_error','dp','binary','cov','excess','tie_error'):
        check[k]=max(float(row[k]) for row in b if row[k]!='')
    stats=dict(n=len(b),maxcheck=check)
    y=[q['finite_dev'] for q in a if q['n']==48 and 0<q['g']<1]
    stats['tests']=[sum(x<=.045 for x in y),len(y),max(y)]
    stats['base']={n:[x['TVuniform'] for x in a if x['n']==n and x['g']==0] for n in (12,24,48)}
    stats['minimum']=all(z[1]<min(z[0],z[2]) for z in stats['base'].values())
    stats['calibration']=stats['base'][48][1]<.08
    report('corner.json',stats)
    assert all(v<(2e-8 if k=='cov' else 2e-9) for k,v in check.items())
if __name__=='__main__': main()
