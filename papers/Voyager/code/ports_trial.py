"""Fixed-design empirical Bernstein sign test at four sites.
Sampling from the exact law of the released endpoints without simulating
the hidden numbers of swaps. No observations from any real system here.
"""
from ports_box import *
from scipy.stats import beta as betad
def ub(r,n,m,span=8,u=.0005):
    c=math.log(2/u)
    return np.sqrt(2*np.maximum(0,r)*c/n)+7*span*c/(3*(n-1))
def addbound(k,n):
    return (betad.ppf(.05,k,n+1-k) if k else 0.,betad.ppf(.95,k+1,n-k) if k<n else 1.)
def calc(a,t,g,ex=False,eq=False):
    w={(0,1):1,(0,2):1,(1,2):1,(0,3):a}
    if eq:w.update({(i,3):a/3 for i in range(3)})
    ps=np.array(list(it.permutations(range(4))))
    col={tuple(q):i for i,q in enumerate(ps)}
    R=np.zeros((24,24))
    for perm,rate in events(4,w,{(0,1,2):g}):
        for i,q in enumerate(ps):R[i,col[tuple(perm[q])]]+=rate
    lam=R.sum(axis=1)[0]
    M=R/lam;pt=np.eye(24)[0]
    coeff=(1/(1+t*lam) if ex else np.exp(-lam*t))
    prob=pt*coeff
    for j in range(1,500):
        pt=pt@M; coeff*=(lam*t/(1+lam*t) if ex else lam*t/j)
        prob+=pt*coeff
        if coeff<1.e-23:break
    assert abs(prob.sum()-1)<1e-12
    prob/=prob.sum()
    if not eq:
        _,p,q=endpoints(a,t,g);assert maxabs(prob-(q if ex else p))<1e-11
    return ps,prob
def run():
    rng=np.random.default_rng(1601288);N=4096; rows=[]
    settings=[('nominal',{}),('exp',dict(ex=True)),('equal',dict(eq=True)),('same',dict(g=0))]
    settings+=[('matched'+str(p),dict(l0=p,l1=p)) for p in (.02,.05,.10,.20)]
    settings+=[('unequal0',dict(l0=.05)),('unequal1',dict(l1=.05)),('weak',dict(g=.25))]
    for a,t in it.product((3,5),(.24,.36)):settings.append(('corner'+str(a)+'_'+str(t),dict(a=a,t=t)))
    for nm,K in settings:
        k=dict(a=4,t=.3,g=1,ex=False,eq=False,l0=0.,l1=0.);k.update(K)
        def f(g):return calc(k['a'],k['t'],g,k['ex'],k['eq'])
        ps,base=f(0)
        _,alt=f(k['g'])
        word=np.array([[tuple(sorted(p[list(ij)]))==uv for ij in pairs(4) for uv in pairs(4)] for p in ps])
        assert maxabs((alt-base)@word)<1e-11 and maxabs(np.einsum('p,pij->ij',alt-base,np.eye(4)[ps]))<1e-11
        A=np.stack([outputs(U,ps)['imbalance'] for U in designs().values()],axis=1)
        D=(A[None,:,:]-A[:,None,:]).reshape(-1,2)
        p=base*(1-k['l0'])+k['l0']/24; q=alt*(1-k['l1'])+k['l1']/24
        law=np.outer(p,q).ravel()
        exact=(q-p)@A
        if k['l0']==k['l1']:assert maxabs(exact-(1-k['l0'])*(alt-base)@A)<2e-14
        for n in (120000,240000):
            cuts=rng.multinomial(n,law,N)
            mu=cuts@D/n;V=(cuts@(D*D)-n*mu**2)/(n-1)
            eps=ub(V,n,mu)
            pass0=mu[:,0]+eps[:,0]<0;pass1=mu[:,1]-eps[:,1]>0
            joint=int(sum(pass0&pass1))
            left,right=addbound(joint,N)
            se=np.sqrt((law@(D**2)-exact**2)/(N*n))
            zz=(mu.mean(0)-exact)/se
            rows.append(dict(setting=nm,n=n,**k,reps=N,detMinus=int(pass0.sum()),detPlus=int(pass1.sum()),
                power=joint/N,passed=joint,LCB95=left,UCB95=right,mTrue=exact[0],mEst=mu[:,0].mean(),
                pTrue=exact[1],pEst=mu[:,1].mean(),mZ=zz[0],pZ=zz[1],rad=np.mean(eps[:,0])))
        print(nm,*(r['passed'] for r in rows[-2:]),flush=True)
    save('ports_power',rows)
def calib():
    rng=np.random.default_rng(1601289);N=4096;rows=[]
    for name,U in designs().items():
        for q,n in it.product((1/3,.5),(100000,1000000)):
            def frame(t,x):
                P,law=calc(4,t,0)
                Q=np.einsum('p,pij->ij',law,np.eye(4)[P])
                prob=np.abs(x)/sum(abs(x)); W=prob[:,None]*Q
                S=sum(abs(x))*np.sign(x[:,None])*x[None,:]
                assert abs(np.sum(W*S)-x.T@Q@x)<1e-12
                h=rng.multinomial(n,W.ravel(),N)
                mu=h@S.ravel()/n;V=(h@(S**2).ravel()-n*mu**2)/(n-1)
                ep=ub(V,n,mu,S.max()-S.min(),.001/12)
                return np.full(N,np.sum(W*S)),mu,np.maximum(mu-ep,0),np.minimum(mu+ep,1)
            def product(t):return np.prod([frame(t,x) for x in U.T],axis=0)
            a=product(.6*q);b=product(.3*q)*product(.3*q)
            actual=(a[0]-b[0])[0]
            Y=a[1]-b[1];lb=np.maximum(0,a[2]-b[3]);up=np.minimum(.25,a[3]-b[2])
            hit=(lb<=actual)&(actual<=up)
            rows.append(dict(name=name,q=q,n=n,reps=N,d=actual,average=np.mean(Y),MCSE=np.std(Y,ddof=1)/np.sqrt(N),hits=int(hit.sum()),
                positive=int(np.sum((lb>0)&(up>=lb))),median2upper=np.median(2*up),median2lower=np.median(2*lb)))
    save('ports_tracer',rows)
if __name__=='__main__':run();calib()
