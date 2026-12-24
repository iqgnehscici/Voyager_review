"""T40b. No outcome fitting. Aggregate all 32 groups per arm, then recompute
the pooled centering and standardized effects for delete-one-group intervals."""
from cubic_grid import *
import numpy as np
from scipy.stats import norm,skellam
from scipy.special import logsumexp
from functools import lru_cache
from collections import defaultdict
@lru_cache(None)
def logp(z,a,b):
    lam=2*z*z/3
    j=np.arange(-90-abs(a)-abs(b),91+abs(a)+abs(b))
    return logsumexp(skellam.logpmf(j,lam,lam)+skellam.logpmf(j+a,lam,lam)+skellam.logpmf(j+b,lam,lam))
@lru_cache(None)
def h(z,r,s):
    a=logp(z,r,s)
    val=sum(math.exp(logp(z,r-v,s-w)-a) for v,w in ((1,0),(0,1),(-1,-1)))-3.
    assert np.isfinite(val)
    return val
def batch(Y,z,ED):
    D,N,a,b=Y.T.astype(np.float64)
    # a=K00-K22, b=K11-K22. A=2(a²+b²-ab)
    assert np.all((N%3==0)&(D>=abs(N)))
    d=D-ED
    A=2*(a*a+b*b-a*b)
    J2=(N*N)/6.
    if z:
        t=(a.astype(np.int64)*65536+b.astype(np.int64))
        keys,index=np.unique(t,return_inverse=True)
        coeff=[]
        for k in keys:
            i=int((k+32768)//65536)
            coeff.append(h(z,i,int(k-65536*i)))
        H=np.array(coeff)[index.reshape(-1)]
    else:H=np.zeros(len(D))
    # raw and squared coordinates for the influence functions
    F=np.stack((d,d*d,J2,A,d*A,d**3,d*H),axis=0)
    vals=np.vstack([F,F**2,F[[4,5]]*F[0]]).mean(axis=1)
    return vals
KEYS=['D','varD','J2','A','cov','skew','efficient']
def compute(R,S):
    # The same Exp(t) moments in both groups. Only finite static x is used here.
    M1=R.mean(0);M2=S.mean(0)
    ctr=(M1+M2)/2
    target=np.array([0,0,0,0,ctr[3],3*ctr[1],0])
    def ef(U):
        V=U[:7]-target*U[0]
        W=U[7:14]+target*target*U[7]
        W[4:6]-=2*target[4:6]*U[14:16]
        return V,W-V*V
    a,v=ef(M1);b,w=ef(M2)
    mean=(v+w)/2;delta=b-a
    stat=delta/np.sqrt(np.where(mean>0,mean,1))
    return np.array([a,b,delta,mean,stat])
def one(Y,G,H):
    n=G['n'];x=G['x'];N=G['trials'];z=G['z'];m=2*n*(-np.expm1(-3*x))
    assert N==H['trials'] and H['x']==x
    F=compute(*Y)
    leave=np.stack([compute(*(np.delete(T,j,axis=0) for T in Y)) for j in range(32)])
    se=leave.std(axis=0,ddof=1)*31/math.sqrt(32)
    F[0:2,0]+=m
    for j,key in enumerate(KEYS):
        if not z and key=='efficient':continue
        unit=math.sqrt(n)/8
        a,b=F[4,j]+np.array([-1,1])*norm.isf(.025)*se[4,j]
        score=F[4,j]**2*unit
        lo=min(a*a,b*b)*unit if a*b>0 else 0.
        hi=max(a*a,b*b)*unit
        yield dict(id=G['id'],other=H['id'],l=G['l'],n=n,kind=G['kind'],lever=G['lever'],x=x,z=z,u=H['u'],
           N=N,key=key,arm0=F[0,j],arm1=F[1,j],delta=F[2,j],se=se[2,j],variance=F[3,j],d=F[4,j],se_d=se[4,j],
           eff=score,eff_lo=lo,eff_hi=hi,ratio=F[2,j]/se[2,j] if se[2,j]>0 else 0.)
def saved():
    with (OUT/'constants.csv').open() as f:
        constants={float(r['z']):float(r['C']) for r in csv.DictReader(f)}
    with (OUT/'calibration.csv').open() as f:
        cal={(int(r['l']),float(r['x']),float(r['u'])):(float(r['cov']),float(r['skew'])) for r in csv.DictReader(f)}
    return constants,cal
def main():
    constants,cal=saved()
    path=ROOT/'build'/'cubic_paths.bin'
    with path.open('rb') as f:g=hashlib.file_digest(f,'sha256').hexdigest()
    Y=np.memmap(path,dtype='<i4',mode='r').reshape(-1,4)
    start=0;data={};store=[];rows=[]
    for t in ledger():
        N=t['trials'];n=t['n'];k=t['id']
        Z=Y[start:start+N];start+=N
        assert len(Z)==N
        mean=-2*n*np.expm1(-3*t['x'])
        B=np.stack([batch(z,t['z'],mean) for z in np.split(Z,32)])
        for j,p in enumerate(B):store.append(dict(id=k,batch=j,**{f'm{i}':x for i,x in enumerate(p)}))
        if t['u']==0:ref=t;A=B
        else:rows+=list(one((A,B),ref,t))
    assert start==len(Y)
    save('batches',store);save('contrasts',rows)
    summary=[];gates=[];flags=[];z0=norm.isf(.025/6)
    for x in rows:
        truth=0. if x['key'] in KEYS[:4] else None
        if x['kind']=='cal' and truth is None:
            truth=cal[(x['l'],x['x'],x['u'])][x['key']=='skew']
        if truth is not None and x['se']>0:
            err=(x['delta']-truth)/x['se']
            if abs(err)>5:flags.append(dict(**x,pred=truth,scaled_error=err))
        if x['kind']=='cal':
            obj=dict(**x,predicted=truth,lo=x['delta']-z0*x['se'],hi=x['delta']+z0*x['se'],scaled_error=err)
            summary.append(obj)
            if x['key']=='cov' and x['u']==1:gates.append(obj)
    assert len(gates)==6
    save('matched',summary)
    c=constants[.5]
    prim=[x for x in rows if x['kind']=='primary']
    t=next(x for x in prim if x['key']=='efficient')
    out=dict(cases=len(ledger()),N=start,digest=g,calibration_pass=all(x['lo']>0 for x in gates),
           hit_cov=sum(int(x['lo']>0) for x in gates),
           inside=sum(int(x['lo']<=x['predicted']<=x['hi']) for x in gates),
           hits=gates,flags=flags,constant=c,primary_pass=bool(t['ratio']>norm.isf(.025) and .5*c<=t['eff']<=1.5*c),
           primary=prim)
    dump('outcome',out)
    print(start,'cal',out['hit_cov'],out['inside'],'flags',len(flags),'primary',out['primary_pass'])
    for x in gates:print(x['l'],x['x'],x['predicted'],x['delta'],x['lo'],x['hi'])
    for x in prim:print(x['key'],x['delta'],x['se'],x['eff'],x['eff_lo'],x['eff_hi'])
if __name__=='__main__':main()
