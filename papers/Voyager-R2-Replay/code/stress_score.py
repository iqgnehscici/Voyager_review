"""T45. Compare perfect, misreported and erased endpoints. Classification is per table."""
from stress_design import *
from scipy.stats import beta
from palette_score import small,MERGE
import hashlib
settings=[(0.,0.),(.01,0.),(.05,0.),(.2,0.),(0.,.01),(0.,.05),(0.,.25),(0.,1.)]
def channel(rng,full,d,e):
    if d==e==0:return full.copy()
    h=rng.binomial(full,1-d)
    if not e:return h
    k=rng.binomial(h,e);h-=k
    p=k.sum(axis=2)
    rs=rng.multinomial(p,np.ones(4)*.25)
    assert np.array_equal(rs.sum(axis=2),p)
    return h+rs
def reconstruct(x,pops,d,e,blind):
    tot=int(pops.sum());n=len(x)
    i=np.arange(4)
    a=x.astype(float)
    if blind:
        d=1-a.sum(axis=(1,2))/tot
        c=a[:,2,[0,1,3]].sum(1)/(3*pops[2])
        a-=pops[None,:,None]*c[:,None,None]
        a[:,2,:]=0.
        a[:,i,i]=0.
        a[:,i,i]=-a.sum(axis=2)
        a[:,2,:]=-a.sum(axis=1)
        assert np.max(np.abs(a.sum(axis=2)))<1.e-7
        return a,d,c
    c=(1-d)*e/4
    a=(a-c*pops[None,:,None])/((1-d)*(1-e))
    a[:,i,i]=0.;a[:,i,i]=-a.sum(axis=2)
    return a,np.full(n,d),np.full(n,c)
def predict(z,M,s,band):
    full=-np.trace(z,axis1=1,axis2=2)
    b=MERGE.T@z@MERGE
    j=b[:,2,0]-b[:,0,2]
    T=b[:,1,1]-b[:,0,0]
    X=z[:,0,3]-z[:,3,0]
    Y=z[:,0,3]+z[:,3,0]-z[:,1,3]-z[:,3,1]
    rho=np.sqrt(s*M)
    t=(np.abs(T)>3+2*rho);v=np.abs(j)<=.16*sqrt(M)
    bad=(full<M)|(full>10*M)|t|v
    if band:
        a=np.abs(X)<=.5+.7*rho
        y=np.abs(Y)<=.5+rho
    else:
        # Exact-zero comparator, with tolerance only for floating subtraction.
        a=np.abs(X)<1.e-9;y=np.abs(Y)<1.e-9
    loc=np.where(a&~y,'U',np.where(y&~a,'D','B'))
    return np.where(bad,'S',loc),loc,dict(D=full,T=T,J=j,X=X,Y=Y,wide_T=t,quiet_J=v,reject=bad)
sqrt=math.sqrt
def controls():
    # Exact channel means by one-particle algebra and a separate conditional simulation.
    R=np.random.default_rng(621450)
    a=np.array([[33,2,0,1],[1,22,1,0],[1,0,81,1],[1,0,1,17]],dtype=np.int64)
    assert np.array_equal(a.sum(0),a.sum(1))
    b=a.sum(0)
    ratios=[]
    for d,e in [(0.,0.),(.06,.03),(0.,.4),(.21,0.)]:
        P=(1-d)*((1-e)*np.eye(4)+e/4)
        o=np.repeat(a[None],50000,axis=0)
        expected=(1-d)*((1-e)*a+b[:,None]*e/4)
        assert np.max(np.abs(a@P-expected))<1.e-10
        v=channel(R,o,d,e)
        assert np.min(v)>=0 and np.max(v.sum(axis=2)-b)<=0
        if d==0:assert np.all(v.sum(axis=2)==b)
        if d==e==0:assert np.array_equal(o,v)
        else:
            u=np.abs(v.mean(axis=0)-expected)/(v.std(axis=0)/np.sqrt(len(v))+1.e-10)
            assert u.max()<6.
            ratios.append(float(u.max()))
        w=reconstruct(expected[None],b,d,e,False)[0][0]
        assert np.max(np.abs(w-(a-np.diag(b))))<1.e-9
    print('T45 synthetic camera mean checks; max absolute studentized differences',ratios)
    return ratios
def score():
    controls()
    for ln in (ROOT/'audit/stress_pre.sha256').read_text().splitlines():
        s,p=ln.split(maxsplit=1)
        assert s==hashlib.sha256((ROOT/p).read_bytes()).hexdigest()
    R=np.random.default_rng(621452)
    seq,geo,raw=design();assert raw==(OUT/'paths.in').read_text()
    p=ROOT/'build/stress_paths.bin'
    z=np.fromfile(p,dtype='<i4').reshape(len(seq),4096,3,4,4)
    assert not z.sum(axis=3).any() and not z.sum(axis=4).any()
    scores=[];measured=[];tests=[];diff=[]
    def one(r,code,q,d,g,mode,v,local,vals):
        h=dict(**r,code=code,M=q,d=d,relative_reset=g,rule=mode)
        n=len(v)
        y=r['law'] if r['law']!='H' else 'S'
        good=v==y;k=int(good.sum())
        l=beta.ppf(.025,k,n-k+1) if k else 0.
        u=beta.ppf(.975,k+1,n-k) if k<n else 1.
        scores.append(dict(**h,**{'n'+j:int((v==j).sum()) for j in 'UDBS'},
                        hits=k,acc=k/n,lo=l,hi=u,nlocal=int(sum(local==y)) if y!='S' and local is not None else None))
        for key,w in vals.items():
            if key in ('D','J','T','X','Y','J2','A','wide_T','quiet_J','reject','d_hat','b_hat4_over_x'):
                measured.append(dict(**h,reading=key,mean=float(w.mean()),var=float(w.var(ddof=1))))
        if r['l']==576 and d==g==0 and r['f'] in (-1,0,1) and (
                (code=='F' and r['f']>=0) or (code=='R' and mode=='known-band')):
            upper=code=='F' and r['f']==1
            target=(.4 if upper else .95) if code=='F' else (.50 if y!='S' else (.65 if r['f']==1 else .8))
            thr=.05/8
            val=(beta.ppf(1-thr,k+1,n-k) if k<n else 1.) if upper else (beta.ppf(thr,k,n-k+1) if k else 0.)
            tests.append(dict(**h,hits=k,acc=k/n,direction='<' if upper else '>',target=target,
                             limit=float(val),passed=bool(val<target if upper else val>target)))
        return good.astype(float)
    for r,Z in zip(seq,z,strict=True):
        t=r['id']
        x=r['x'];m=r['m'];a=Z.astype(np.int64)
        v,o=small(dict(q=m**.25,m=m),a[:,0])
        one(r,'F',m,0.,0.,'F',v,None,o)
        for c,tag in enumerate('FRW'):
            if c==0:continue
            M=m if tag=='R' else m/4
            pop=np.array([geo[t*3+c][f'n{i}'] for i in range(4)])
            full=a[:,c]+np.diag(pop)[None]
            assert np.min(full)>=0 and np.array_equal(full.sum(1),full.sum(2))
            for d,g in settings:
                V=channel(R,full,d,g*x)
                oks={}
                for blind in ([False,True] if tag=='W' else [False]):
                    K,de,br=reconstruct(V,pop,d,g*x,blind)
                    if not blind and d==g==0:assert np.array_equal(a[:,c],K)
                    rr=de+4*br/x if blind else np.full(len(K),d+g)
                    for band in ([True] if blind else [True,False]):
                        y,loc,vals=predict(K,M,rr,band)
                        mode='estimated-band' if blind else ('known-band' if band else 'known-zero')
                        if blind:vals.update(d_hat=de,b_hat4_over_x=4*br/x)
                        oks[mode]=one(r,tag,M,d,g,mode,y,loc,vals)
                for mode,u in oks.items():
                    if mode=='known-band':continue
                    zt=u-oks['known-band']
                    diff.append(dict(**r,code=tag,d=d,relative_reset=g,rule=mode,
                                  net=zt.mean(),se=zt.std(ddof=1)/sqrt(len(zt)),
                                  plus=int((zt>0).sum()),minus=int((zt<0).sum())))
    assert len(tests)==8
    save('scores',scores);save('moments',measured);save('tests',tests);save('differences',diff)
    (OUT/'decision.json').write_text(json.dumps(dict(results=tests,passed=sum(q['passed'] for q in tests),
        sha256=hashlib.sha256(p.read_bytes()).hexdigest()),indent=1,allow_nan=False)+'\n')
    for k in tests:print(*(k[x] for x in ['law','f','code','hits','acc','limit','target','passed']))
if __name__=='__main__':
    import sys
    controls() if '--test' in sys.argv else score()

