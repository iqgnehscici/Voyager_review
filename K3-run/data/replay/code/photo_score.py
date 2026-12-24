"""T39c–d. Fixed single-frame diagnostics, cumulants and unconditioned errors."""
from photo_grid import *
from scipy.stats import beta, norm, skellam, poisson
from scipy.special import gammaln
import hashlib
def read():
    Y=np.fromfile(ROOT/'build'/'paths.bin',dtype='<i4').astype(np.int64).reshape(-1,4)
    i=0
    for h in grid():
        n=h['n']; Z=Y[i:i+h['N']];i+=h['N']
        assert len(Z)==h['N']
        K=np.zeros((len(Z),3,3),np.int64);K[:,:2,:2]=Z.reshape(-1,2,2)
        K[:,2,:2]=n-K[:,:2,:2].sum(axis=1)
        K[:,:,2]=n-K[:,:,:2].sum(axis=2)
        assert (K>=0).all() and (K.sum(1)==n).all() and (K.sum(2)==n).all()
        yield h,K
    assert i==len(Y)
def errors(x,total,m=1):
    y=.025/m
    return dict(hits=int(x),rate=x/total,lower=beta.ppf(y,x,total-x+1) if x else 0.,
                upper=beta.ppf(1-y,x+1,total-x) if x<total else 1.)
def calc(K):
    d=np.diagonal(K,0,1,2)
    R3=3*d-d.sum(axis=1,keepdims=True)
    c=np.arange(3)
    a=K[:,(c+1)%3,c];b=K[:,c,(c+1)%3]
    D=(a+b).sum(axis=1);J=(a-b).sum(axis=1)/np.sqrt(6)
    return D,J,R3
def decision(D,J,A,r=0,rule='main',l0=48):
    if rule=='slow':
        return (D>=l0)&(D>0)&(np.abs(J)>(r+l0**(-1/80))*np.sqrt(D))&(A<=l0**(-1/16)*D)
    return (D>=48)&(np.abs(J)>(r+.08)*np.sqrt(D))&(A<=(0. if rule=='equal' else .002)*D)
def samples(Y,k,R):
    # vector of sample sizes k per row, hypergeometric draws without replacement
    t=Y.sum(1);k=np.broadcast_to(k,t.shape).copy()
    y=np.zeros_like(Y)
    for j,x in enumerate(Y.T[:-1]):
        i=k>0
        y[i,j]=R.hypergeometric(x[i],t[i]-x[i],k[i])
        t-=x
        k-=y[:,j]
    y[:,-1]=k
    assert (y<=Y).all() and (y>=0).all()
    return y
def thin(h,K):
    n=h['n']
    D=calc(K)[0]
    lam=2*n*(-np.expm1(-3*h['x']))
    for j,p0 in enumerate([.25,.5,.90,.99,1.,1.-n**(-.25)]):
        for which in ('all','active'):
            act=which=='active'
            k=math.ceil((lam if act else 3*n)*p0)
            Kp=K.copy()
            if act:Kp[:,range(3),range(3)]=0
            a=[]
            for b,Y in enumerate(np.split(Kp,32)):
                R=np.random.default_rng(seed(h['id'],b,','+which+str(j)))
                Z=Y.reshape(len(Y),9)
                a.append(samples(Z,np.minimum(k,Z.sum(1)),R).reshape(Y.shape))
            G=np.concatenate(a)
            d,u,raw=calc(G)
            p=np.minimum(1,k/np.maximum(D,1)) if act else k/(3*n)
            dp=D if act else d/p
            c=np.array([1,2,0]);v=np.array([2,0,1])
            r=(3*(G[:,c,v]+G[:,v,c])-d[:,None])/2
            if not act and p==1:assert np.array_equal(r,raw)
            for mod in (['move','gate90'] if act else ['reconstruct','raw']):
                w=raw if mod=='raw' else r
                B=(w.astype(float)**2).sum(1)/(3*p*p)
                pred=decision(dp,u/p,B)
                if mod=='gate90':pred&=D<=k/.9
                yield dict(id=h['id'],n=n,l=h['l'],theta=h['theta'],mode=mod,p=p0,k=k,EU=np.mean(p),N=len(pred),
                    **errors(pred.sum(),len(pred)))
def theoretical(v2,v3):
    plus=(v2+v3)/6;minus=(v2-v3)/6
    xx=np.arange(-60,61)
    law=(skellam.pmf(xx,plus,minus) if minus>1e-10 else poisson.pmf(xx,plus))
    return (law**3).sum()
def central(a):
    b=len(a)
    c=a-a.mean(0)
    return np.array([1.5*(c**2).sum(1).sum()/(b-1),4.5*b*(c**3).sum(1).sum()/((b-1)*(b-2))])
def cumulants(h,R3):
    R=R3.astype(float)/3.
    N=len(R)
    raw=np.stack([1.5*(R**2).sum(1),4.5*(R**3).sum(1),(R3==0).all(1)],axis=1)
    v=raw.mean(0);se=raw.std(0,ddof=1)/math.sqrt(N)
    bn=raw.reshape(32,N//32,3).mean(1)
    bc=np.array([central(z) for z in np.split(R,32)])
    bse=bn.std(0,ddof=1)/math.sqrt(32)
    a,b='','';p0='';n=h['n'];z=h['z']
    if h['part']=='d':
        a,b=dict(A=(4,0),B=(4,0),C=(4,4),D=(8,4))[h['lever']]
        a*=z*z;b*=z*z;p0=theoretical(a,b)
    elif h['part']=='triad':
        a=1.44;b=h['lever']*.72;p0=theoretical(a,b)
    elif h['part']=='stress' and h['host']=='shuffle':
        a=n*n/(3*n-1);b=n**3/((3*n-1)*(3*n-2))
    elif h['part']=='asymm':
        a,b=2.,0.
    norm=central(R)
    cols=dict(meanR0=R.mean(0)[0],meanR1=R.mean(0)[1],meanR2=R.mean(0)[2],c2=norm[0],c3=norm[1],
              bc2=bc[:,0].std(ddof=1)/math.sqrt(32),bc3=bc[:,1].std(ddof=1)/math.sqrt(32))
    for j,k in enumerate(['v2','v3','p0']):
        cols[k]=v[j];cols['se'+k]=se[j];cols['bse'+k]=bse[j];cols['target'+k]=(a,b,p0)[j]
    batches=[dict(id=h['id'],batch=j,v2=x,v3=y,p0=z,c2=u,c3=w) for j,((x,y,z),(u,w)) in enumerate(zip(bn,bc))]
    return cols,batches
def run():
    stats=[];safety=[];thinned=[];batches=[];trials=[]
    for h,K in read():
        D,J,R=calc(K)
        n,x=h['n'],h['x']
        lam=-2*n*np.expm1(-3*x)
        A=(R.astype(float)**2).sum(1)/3
        s=dict(**h,D=D.mean(),J=J.mean(),J2=(J**2).mean(),A=A.mean(),V=D.var(ddof=1),seD=D.std(ddof=1)/np.sqrt(len(D)),
             seA=A.std(ddof=1)/np.sqrt(len(D)),seJ2=(J**2).std(ddof=1)/np.sqrt(len(D)))
        if h['part'] in ('d','triad','stress','asymm','late'):
            v,b=cumulants(h,R);s.update(v);batches+=b
        if h['lever']=='2/3' and h['l'] in (48,192,768):thinned+=list(thin(h,K))
        stats.append(s)
        for r in ([0.,.25,.5,1.,2.] if h['lever']=='2/3' else [0.]):
            for test in ('main','equal','slow'):
                hits=decision(D,J,A,r,test,lam/2)
                rate=errors(hits.sum(),len(hits))
                safety.append(dict(**h,r=r,rule=test,**rate,limit=2*norm.sf(np.sqrt(2)*r)))
                if r==0. and test=='main':
                    for j,z in enumerate(np.split(hits,32)):
                        trials.append(dict(id=h['id'],batch=j,hits=int(z.sum()),N=len(z)))
    save('stats',stats);save('batches',batches);save('rates',safety);save('rates_batch',trials);save('thin',thinned)
    # 2 one-sided limits at .025 each. Same endpoints as nominal marginal 95% CP.
    main=[x for x in safety if x['r']==0 and x['rule']=='main' and x['lever']=='2/3' and x['l']==768]
    assert len(main)==2 and main[0]['theta']==0 and main[1]['theta']==1
    d=[x for x in stats if x['part']=='d' and x['l']==768]
    zcrit=norm.ppf(1-.025/4);comps=[]
    for z in (.5,1.):
        Y={x['lever']:x for x in d if x['z']==z}
        for name in ('v2','v3'):
            for se in ('se','bse'):
                delta=Y['C'][name]-Y['A'][name]
                u=np.hypot(Y['C'][se+name],Y['A'][se+name])
                lo=delta-zcrit*u;hi=delta+zcrit*u
                ok=(lo>2*z*z if name=='v3' else max(abs(lo),abs(hi))<.15*4*z*z)
                comps.append(dict(z=z,name=name,method=se,difference=delta,se=u,lo=lo,hi=hi,passed=bool(ok)))
    errs=[]
    for y in d:
        for key in ('v2','v3','p0'):
            truth=y['target'+key]
            ep=(.03 if key=='p0' else (.08 if key=='v2' else .15)*max(1,y['targetv2']))
            w=norm.ppf(1-.025/24)*y['se'+key]
            errs.append(dict(id=y['id'],case=y['lever'],z=y['z'],key=key,target=truth,tol=ep,observed=y[key],
                 lower=y[key]-w,upper=y[key]+w,absolute=abs(y[key]-truth),hit=abs(y[key]-truth)<ep,
                 interval_inside=abs(y[key]-truth)+w<ep))
    save('gate_d',errs);save('contrast',comps)
    out=dict(cases=len(stats),N=sum(y['N'] for y in stats),stream=hashlib.sha256((ROOT/'build/paths.bin').read_bytes()).hexdigest(),
             main=main,passed_single=bool(main[0]['lower']>=.75 and main[1]['upper']<=.025),
             contrast=comps,passed_contrast=all(x['passed'] for x in comps if x['method']=='se'),
             target_hits=sum(int(x['hit']) for x in errs),simultaneous_inside=sum(int(x['interval_inside']) for x in errs))
    print(out);dump('outcome',out)
if __name__=='__main__':run()
