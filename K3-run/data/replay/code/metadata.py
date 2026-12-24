"""F. Blind-clock rate experiment. No fitting of exponents. Run as python code/metadata.py."""
import math,json,csv,time
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.special import expit
from exchange import five,lap,lift,basis,pmats,wedges,generator,states,pairs
from scipy.linalg import eigh
out=Path('results/metadata');out.mkdir(exist_ok=True)
def setup(n):
    if n==3:
        w=np.ones(3);faces=[(0,1,2)];g=np.array([.25])
    if n==5:
        _,w,faces,g,_=five();g=g/2
    if n==6:
        faces=[(0,1,2),(3,4,5)]
        w=np.array([float(any(i in z and j in z for z in faces) or (i,j)==(2,3)) for i,j in zip(*pairs(n))])
        g=np.array([.25,.65])
    lam=np.linalg.eigvalsh(lift(lap(n,w)))[-1]
    return n,w/lam,faces,g/lam
@lru_cache(None)
def pre(n):
    n,w,F,g=setup(n)
    P=pmats(n);EP=wedges(n)
    L=lap(n,w);A=lift(L);U=basis(n,F)
    H=A-6*(U*g)@U.T
    Q=-generator(n,w,F,g).toarray()
    l,V=eigh(Q,driver='evd')
    l[abs(l)<1e-12]=0
    assert l.min()>=0
    edge={v:j for j,v in enumerate(zip(*pairs(n)))}
    return P.reshape(len(P),-1),EP.reshape(len(EP),-1),l,V,L,H,F,6*g,edge
def probs(n,lam,j,W):
    P,EP,l,V,*_=pre(n)
    r=lam*l/np.exp(j*W)
    phi=1-(np.log1p(r)-np.log1p(r*np.exp(-W)))/W
    p=V@(phi*V[0])
    assert min(p)>-1.e-12 and abs(p.sum()-1)<1.e-11
    return np.maximum(p,0.)/np.maximum(p,0.).sum()
def triangle(lam,rho,j,W):
    v=lam/np.exp(j*W)
    def f(t):return 1-(np.log1p(t*v)-np.log1p(t*v*np.exp(-W)))/W
    a=f(.5);b=f(1-rho)
    eq=(states(3)==np.arange(3)).sum(1)
    return np.choose(eq,[(1-2*a+b)/6,(1-b)/6,0.,(1+4*a+b)/6])
def setup_h():
    rows=[];err=0.
    w=np.ones(3)/6;F=[(0,1,2)]
    l,V=eigh(-generator(3,w,F,[.28/6]).toarray());l[abs(l)<1e-12]=0
    for d in (2,4,8):
        for m in (1,2,4,8):
            J=min(m,d);W=d/J
            for t in np.linspace(0,d,121):
                lam=np.exp(t)
                a=[]
                for j in range(J):
                    p=triangle(lam,.25,j,W);q=triangle(lam,.28,j,W)
                    r=lam*l*np.exp(-j*W)
                    v=V@((1-(np.log1p(r)-np.log1p(r*np.exp(-W)))/W)*V[0])
                    err=max(err,abs(p-probs(3,lam,j,W)).max(),abs(q-v).max())
                    a.append(.5*np.sum((np.sqrt(p)-np.sqrt(q))**2))
                rows.append(dict(d=d,M=m,J=J,loglam=t,H2=np.mean(a),scaled=np.mean(a)*max(d,d*d/m)/.01**2))
    assert err<1.e-10
    save('hellinger',rows)
    return err
def save(name,rows):
    with (out/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def step(t):
    p=np.clip(t,1.e-8,1.-1.e-8)
    return expit(1./(1.-p)-1./p)
def chi(z):return step(2*z-1)
def calcY(m,op,W):
    H=m@op;size=int(round(np.sqrt(H.shape[-1])))
    A=H.reshape(*H.shape[:-1],size,size)
    return W*(np.eye(size)-.5*(A+np.swapaxes(A,-1,-2)))
def spectral(Y,W,j,J,gate=False,oracle=False):
    e,V=np.linalg.eigh(Y)
    e=np.maximum(0,e)
    if gate:f=step((e-.06)/.14)
    else:
        x=np.expm1(np.minimum(e,W)) / np.maximum(1.-np.exp(np.minimum(e-W,0)),1.e-14)
        q=1.-chi(x/(np.exp(W)*(2 if oracle or j==J-1 else 1)))
        if j>0 and not oracle:q*=chi(x)
        f=x*np.exp(j*W)*q
    return (V*f[...,None,:])@np.swapaxes(V,-1,-2)
def rates(Y,Z,F,edge):
    # gamma_f for i<j<k, A_{ij,jk} = -L_{ik}
    return np.stack([3*(-Y[...,i,k]-Z[...,edge[i,j],edge[j,k]]) for i,j,k in F],axis=-1)
def samples(n,lam,d,m,idx,N,p):
    J=min(d,m)
    draws=[]
    for rep in range(100):
        rng=np.random.default_rng([620438,d,m,n,idx,N,rep])
        counts=rng.multinomial(N,np.ones(J)/J)
        pool=[]
        for c,pr in zip(counts,p):
            b,e=divmod(c,4)
            q=rng.multinomial(int(b),pr,size=4)
            pool.append(np.vstack([q,rng.multinomial(int(e),pr)]))
        draws.append(pool)
    r=np.asarray(draws)
    assert np.all(r.sum((1,2,3))==N)
    return r
def estim(data,op,W,jref):
    B,J,_,P=data.shape
    total=data.sum((1,2));z=calcY(total/total.sum(1,keepdims=True),op,J*W)
    blind=spectral(z,J*W,0,1)
    proof=0.;pooled=0.
    for j in range(J):
        u=data[:,j].sum(1);v=u.sum(1)
        full=calcY(u/v[:,None].clip(min=1),op,W)
        if j==jref:oracle=spectral(full,W,j,J,oracle=True)
        use=v>0
        pooled+=spectral(full,W,j,J)*use[:,None,None]
        pieces=data[:,j,:4]
        den=pieces.sum(-1,keepdims=True)
        b=calcY(pieces/np.maximum(den,1.),op,W)
        z=spectral(b[:,0],W,j,J)
        if j>0:
            for r in (3,2,1):z=spectral(b[:,r],W,j,J,gate=True)@z
        use=(v>=total.sum(1)/(2*J))&(den[:,0,0]>0)
        proof+=z*use[:,None,None]
    return np.stack([proof,pooled,blind,oracle],0)
def run():
    h=setup_h();rows=[];allerrs=[];cases=[];mx=0.;t=time.monotonic()
    for n in (3,5,6):
        P,EP,l,V,L,H,F,g,edge=pre(n)
        for d in (2,4,8):
            for m in (1,2,4,8):
                J=min(d,m);W=d/J
                scales=sorted(set([0.,d/2,d]+[z*W+q for z in range(1,J) for q in (0.,-np.log(2))]))
                for idx,u in enumerate(scales):
                    lam=np.exp(u);p=[probs(n,lam,j,W) for j in range(J)]
                    jref=min(J-1,int(np.floor(u/W)))
                    exact=np.array(p)[None,:,None,:]*np.ones((1,J,4,1))
                    exact=np.concatenate((exact,np.zeros_like(exact[:,:,:1])),axis=2)
                    for mat,op in [(L,P),(H,EP)]:
                        err=np.max(abs(estim(exact,op,W,jref)[:,0]/lam-mat))
                        mx=max(mx,err)
                    for N in (2048,8192,32768):
                        a=samples(n,lam,d,m,idx,N,p)
                        estimates=rates(estim(a,P,W,jref),estim(a,EP,W,jref),F,edge)
                        e=np.sqrt(np.mean((estimates/lam-g)**2,axis=2))
                        allerrs.append(e)
                        desc=dict(n=n,d=d,M=m,J=J,loglam=u,idx=idx,N=N)
                        cases.append(desc)
                        for name,v in zip(('four','pooled','no_tags','oracle'),e):
                            rows.append(dict(**desc,estimator=name,median=np.median(v),p90=np.quantile(v,.9),
                              rms=np.sqrt(np.mean(v*v)),maxerr=max(v),lt01=np.mean(v<=.01),lt05=np.mean(v<=.05),lt10=np.mean(v<=.1)))
            print(n,d,len(cases),round(time.monotonic()-t,1),mx,flush=True)
    save('frames',rows);save('rows',cases)
    np.savez_compressed(out/'raw.npz',errors=np.array(allerrs))
    summary=dict(hellinger=h,inversion=mx,cases=len(cases),seeds=len(cases)*100)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)
    assert mx<1e-10
if __name__=='__main__':run()

