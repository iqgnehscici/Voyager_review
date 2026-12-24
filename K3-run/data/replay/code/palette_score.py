"""T43 locked small-rate and arbitrary-rate classifiers."""
from palette_design import *
from scipy.stats import beta
import hashlib
def metric(x):
    w=np.diagonal(x,axis1=1,axis2=2)
    D=-w.sum(axis=1)
    r3=3*w+D[:,None]
    c=np.arange(3)
    J=(x[:,(c+1)%3,c]-x[:,c,(c+1)%3]).sum(1)
    return D,J**2/6,(r3*r3).sum(1)/3,r3
def small(d,z):
    D,J,A,_=metric(z[:,:3,:3])
    m=d['m'];q=d['q']
    v=np.where((D<m)|(D>10*m)|(J<=q/2),'S',np.where(A<=2*q,'D',np.where(J<=m/q,'U','B')))
    return v,dict(D=D,J2=J,A=A)
def general(d,z):
    D,J,A,r3=metric(MERGE.T@z@MERGE)
    h=d['h'];m=d['m'];q=d['q']
    rho=(4*h)/(18-10*h)
    V=((r3-rho*D[:,None]*np.array([-1,-1,2]))**2).sum(1)/3
    bad=(D<m)|(D>10*m)|(J<=.015*h**.25*D)|(V>.8*h**.75*D)
    Y=subtract(z)
    _,j,a,r=metric(Y)
    # If A and J^2 are both below threshold, choose balanced, as in T41.
    u=j<=math.sqrt(q);w=a<=2*math.sqrt(q)
    v=np.where(bad,'S',np.where(u&~w,'U',np.where(~u&w,'D','B')))
    return v,dict(D=D,J2=J,A=A,V=V,sq_j=j,sq_a=a,first_stage=bad,
                   outside=(D<m)|(D>10*m),small_J=J<=.015*h**.25*D,large_V=V>.8*h**.75*D)
def point(h,a,out):
    q=dict(**h,code=a)
    for v,y in out.items():
        q[v]=float(y.mean());q[v+"_se"]=float(y.std(ddof=1)/math.sqrt(len(y)))
        if v=='D':
            q['varD']=float(y.var(ddof=1))
            q['varD_se']=float(((y-y.mean())**2).std(ddof=1)/math.sqrt(len(y)))
    return q
def score():
    p=ROOT/'build'/'palette_paths.bin'
    z=np.fromfile(p,dtype='<i4').astype(np.int64).reshape(-1,3,4,4)
    assert not z.sum(axis=-1).any() and not z.sum(axis=-2).any()
    alpha=.005;offset=0;res=[];measure=[];paired=[];means=[]
    stats=grids()
    for r in cases():
        m=r['m'];n=r['N'];law=r["law"]
        Z=z[offset:offset+n];offset+=n
        D,J,A,_=metric(Z[:,0,:3,:3])
        measure.append(point(r,"d",dict(D=D,J2=J,A=A)))
        for i,tag in enumerate(['d','F','G']):
            Y=Z[:,i]
            for k in range(16):
                v=Y.reshape(n,-1)[:,k]
                means.append(dict(**r,code=tag,row=k//4,col=k%4,mean=v.mean(),se=v.std(ddof=1)/math.sqrt(n)))
        ok=[]
        for i,(tag,fun) in enumerate(zip(('F','G'),(small,general))):
            v,y=fun(r,Z[:,i+1])
            measure.append(point(r,tag,y))
            label='S' if law=='H' else law
            good=v==label;ok.append(good)
            k=int(good.sum())
            lo=beta.ppf(alpha,k,n-k+1) if k else 0.
            hi=beta.ppf(1-alpha,k+1,n-k) if k<n else 1.
            upper=tag=='F' and law=='H'
            aim=.20 if upper else (.8 if label=='S' else .6)
            main=r['q']==8 and r['kappa']==12
            row=dict(**r,code=tag,**{'p'+key:(v==key).mean() for key in 'UDBS'},
                     hits=k,accuracy=k/n,side='upper' if upper else 'lower',
                     limit=hi if upper else lo,bar=aim,primary=main)
            if main:row['passed']=bool(hi<aim if upper else lo>aim)
            res.append(row)
        w=ok[1].astype(float)-ok[0].astype(float)
        paired.append(dict(**r,Fonly=int(sum(w<0)),Gonly=int(sum(w>0)),difference=w.mean(),se=w.std(ddof=1)/math.sqrt(n)))
    assert offset==len(z)
    primary=[r for r in res if r['primary']]
    assert len(primary)==10
    table("confusion",res);table("moments",measure);table("paired",paired);table("means",means)
    put("decision",dict(N=offset,primary=primary,passed=sum(r['passed'] for r in primary),
                     hash=hashlib.sha256(p.read_bytes()).hexdigest()))
    for a in primary:print(a['law'],a['code'],a['hits'],a['accuracy'],a['limit'],a['passed'])
if __name__=='__main__':score()
