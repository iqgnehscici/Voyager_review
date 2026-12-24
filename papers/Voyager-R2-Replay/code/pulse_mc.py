"""T19B. Independent event-level arrival simulation. It never samples the six-atom formula."""
from tricolor import *
from scipy.stats import binomtest
L=32768
strength=(0.,.5,1.)
def event_batch(n,m,t,g,rng):
    # homogeneous Poisson superposition. Conditional order is iid. Vectorize
    # over independent tiles. In each tile every local event is an actual swap or turn.
    J=m*n; R=3*(1-g)+2*g
    a=rng.poisson(t*R,J)
    X=np.broadcast_to(np.arange(3,dtype=np.int8),(J,3)).copy()
    for step in range(a.max()):
        ix=np.flatnonzero(a>step)
        x=rng.random(len(ix))*R
        turn=x<2*g
        if g>0:
            ii=ix[turn]
            X[ii]=(X[ii]+np.where(x[turn]<g,1,-1)[:,None])%3
        if g<1:
            ii=ix[~turn]
            # reflection p(i) = k-i mod 3. Each interchanges one pair.
            k=np.floor((x[~turn]-2*g)/(1-g)).astype('int8')
            X[ii]=(k[:,None]-X[ii])%3
    assert np.all(np.sort(X,axis=1)==np.arange(3))
    X=X.reshape((m,n,3))
    X=(X+np.arange(n)[None,:,None]%3)%3
    idx=(np.arange(m)[:,None,None]*3+X)*3+np.arange(3)
    return np.bincount(idx.ravel(),minlength=m*9).reshape((m,3,3))
def jitter(a,rng,r,side):
    K=a.swapaxes(1,2) if side else a
    V=np.zeros_like(K)
    # retain labels w.p. r and resample from all three otherwise
    for j in range(3):
        x=rng.binomial(K[:,j,:],(1+2*r)/3)
        y=rng.binomial(K[:,j,:]-x,.5)
        V[:,j,:]+=x
        V[:,(j+1)%3,:]+=y
        V[:,(j+2)%3,:]+=K[:,j,:]-x-y
    return V.swapaxes(1,2) if side else V
def observe(K,t,rng):
    if t in (0,1):
        r=[.5,.8][t]
        return rng.binomial(K,r),r,r
    if t in (2,5,6):
        steps={2:1,5:2,6:4}[t];V=K
        for _ in range(steps):
            V=jitter(jitter(V,rng,.8,True),rng,.9,False)
        assert np.all(V.sum(axis=(1,2))==K.sum(axis=(1,2)))
        return V,1.,(.8*.9)**(2*steps)
    p={3:.5,4:.75}[t]
    a=rng.binomial(K[:,:2,:],p)
    V=K.copy()
    V[:,:2,:]+=a[:,::-1,:]-a
    return V,1.,1-2*p
def compare(v,x,cutoff):
    sd=v.std(ddof=1);se=sd/sqrt(len(v));d=v.mean()-x
    return dict(mean=v.mean(),SE=se,sd=sd,delta=d,pass_check=int(abs(d)<=max(1e-10,cutoff*se)))
def main():
    a=[];u=[];p=[];test=[];r0={}
    for n in (3,12,48,192):
        for iq,q in enumerate(QS):
            for ig,g in enumerate(strength):
                rng=np.random.default_rng([53105,n,iq,ig])
                K=np.concatenate([event_batch(n,512,-log(q)/3,g,rng) for _ in range(L//512)])
                assert np.all(K.sum(1)==n) and np.all(K.sum(2)==n)
                F=powers(K,n)
                f,r=params(q,g)
                for j,(s,t) in enumerate(((binary(K,n),f),(F[:,0]*.5,f*(1+r)),(F[:,1]*.5,f*(1-r)))):
                    row=dict(n=n,q=q,g=g,L=L,stat=j,target=t,**compare(s,t,norm.ppf(1-.01/216)))
                    a.append(row)
                if g!=.5:
                    x=int(np.sum(F[:,1]<1e-10))
                    z=tie(n,q) if g==0 else 1.
                    ci=binomtest(x,L).proportion_ci(confidence_level=1-.01/12)
                    u.append(dict(n=n,q=q,g=g,L=L,circ=x,prob=z,rate=x/L,lo=ci.low,hi=ci.high,cover=int(ci.low<=z<=ci.high)))
                if n==3 or iq!=1:continue
                for h in range(7):
                    V,eta,x=observe(K,h,np.random.default_rng([53106,n,ig,h]))
                    B=powers(V,n,eta);v=(B[:,0]-B[:,1])/4
                    p.append(dict(n=n,g=g,L=L,channel=h,target=x*r,**compare(v,x*r,norm.ppf(1-.01/126))))
                    if g==0:r0[n,h]=rule(B,x)
                    if g==1:
                        v=rule(B,x);b=r0[n,h]
                        sep=v.mean()-b.mean()
                        test.append(dict(n=n,channel=h,rho=x,limit=tv(x),sep=sep,
                          SE=np.hypot(eber(v),eber(b)),diff=abs(sep-tv(x)),size=b.mean(),power=v.mean()))
        print('events',n)
    for f,rows in zip(('event','event_ties','degraded','rule'),(a,u,p,test)):write(f+'.csv',rows)
    report('pulse.json',dict(event=sum(x['pass_check'] for x in a),alarms=[x for x in a if not x['pass_check']],
        circ=sum(x['cover'] for x in u),bad_circ=[x for x in u if not x['cover']],
        degraded=sum(x['pass_check'] for x in p),failures=[x for x in p if not x['pass_check']],
        accuracy=sum(x['diff']<=.04 for x in test if x['n']==192),
        worst=max(x['diff'] for x in test if x['n']==192)))
if __name__=='__main__':main()
