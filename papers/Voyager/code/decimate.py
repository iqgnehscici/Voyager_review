"""Check renewal rescaling against a full-permutation chain.
The projected-then-compounded process is an explicit artificial reset.
"""
from twin_power import *
def clocks(x):
    x=np.asarray(x,float)
    return {'constant':np.exp(-x),'exp':1/(1+x),'gamma.5':(1+2*x)**(-.5),
       'gamma2':(1+x/2)**(-2),'gamma4':(1+x/4)**(-4),
       'uniform':np.exp(-x)*np.sinc(1j*x/(4*np.pi)).real if np.all(x<90) else np.exp(-.75*x)*(-np.expm1(-.5*x))/(.5*x)}
def thin(y,p):return p*y/(1-(1-p)*y)
def ren(E,p,T,kind):return thin(clocks(E*p*T)[kind],p)
def comp(z,p):
    return p*z@la.inv(np.eye(len(z))-(1-p)*z)
def memory(z,X,V):
    D=np.eye(len(X))-z@z.T
    Q=la.null_space(z.T)
    return z.T@X@z-z.T@X@Q@la.inv(np.eye(Q.shape[1])+Q.T@X@Q)@Q.T@X@z
def exactgen(w,alt):
    G=np.zeros((720,720))
    for p,r in events(6,w,g if alt else {}):
        if tuple(p) not in px: px[tuple(p)]=np.asarray([pmap[tuple(p[y])] for y in perms])
        G[np.arange(720),px[tuple(p)]]-=r;G[np.diag_indices(720)]+=r
    E,V=la.eigh(G)
    assert E.min()>-1.e-12 and sum(E<1.e-9)==1
    E[E<1.e-10]=0
    return E,V
def memrun():
    semigroup=[];rows=[];ctr=[]
    for tag in clocks(0):
        x=np.geomspace(1e-6,40,1200)
        for p,q in it.product([.125,.5,.9],repeat=2):
            diff=abs(thin(ren(x*q,p,1,tag),q)-ren(x,p*q,1,tag))
            semigroup.append(dict(clock=tag,p=p,q=q,max_diff=diff.max()))
    for name,n,w,G,t in hosts()[1:3]:
        # Evaluate centered wedges and the full reference, not estimated matrices
        apertures={'P':G[0],'Q':G[1],'all':[[i] for i in range(n)],'two':[G[0][0]+G[0][1],G[0][2]]}
        X={key:wedge(blocks(n,v)) for key,v in apertures.items()}
        currents={key:color_R_C(blocks(n,v),perms)[1] for key,v in apertures.items()}
        E0,V0=exactgen(w,False);E1,V1=exactgen(w,True)
        A,H,C=matrix(n,w,g)
        for key,z in X.items():
            I=np.eye(len(A));I0=np.eye(z.shape[1])
            J=[]
            for D in [A,H]:
                full=z.T@la.inv(I+.8*D)@z
                coarse=la.inv(I0+.8*z.T@D@z)
                schur=la.inv(I0+memory(z,.8*D,None))
                J.append([np.trace(full),np.trace(coarse),np.linalg.norm(full-schur),la.eigvalsh(full-coarse).min()])
            c0,c1,e,q=J[0];c2,c3,f,r=J[1]
            ctr.append(dict(host=name,camera=key,direct_C=np.trace(z.T@C@z),truth=c2-c0,reset=c3-c1,schur=max(e,f),eig=min(q,r),bias=c3-c1-c2+c0))
        for j in range(19):
            p=2.**(-j)
            for tag in clocks(0):
                P0=(V0[0]*ren(E0,p,.8,tag))@V0.T
                P1=(V1[0]*ren(E1,p,.8,tag))@V1.T
                calc=[Lsym(X0,lambda y:clocks(.8*p*y)[tag]) for X0 in [A,H]]
                true=[Lsym(X0,lambda y:ren(y,p,.8,tag)) for X0 in [A,H]]
                for key,z in X.items():
                    Z=[z.T@MM@z for MM in true]
                    B=[comp(z.T@M@z,p) for M in calc]
                    D=[la.eigvalsh(K-O)[0] for K,O in zip(Z,B)]
                    x=np.trace(Z[1]-Z[0]);b=np.trace(B[1]-B[0])
                    xx=(P1-P0)@currents[key]
                    rows.append(dict(host=name,k=j,p=p,clock=tag,camera=key,truth=x,reset=b,perm=xx,err=abs(xx-x),
                            eig=min(D),gap0=np.trace(Z[0]-B[0]),gap1=np.trace(Z[1]-B[1]),bias=b-x))
    save('rg_composition',semigroup);save('rg_merges',rows);save('rg_memory',ctr)
    print('semigroup',max(a['max_diff'] for a in semigroup))
    print('permutation comparison',max(r['err'] for r in rows),'memory psd',min(r['eig'] for r in rows),'schur',max(r['schur'] for r in ctr))
def pairrun():
    rng=np.random.default_rng(20262133);rows=[]
    for (name,n,w,G,t),N in zip(hosts()[1:3],[269699,9598]):
        null,alt=[law(w,x)['fixed'] for x in [False,True]]
        C=score(G)['C']
        P=null/null.sum();Q=alt/alt.sum()
        mean,C0=moments(P,C)
        def v(x):return x@C0@x
        s1=np.sqrt(v(np.array([-1,1]))/N);s2=np.sqrt((v(np.array([1,0]))+v(np.array([.5,.5])))/N)
        Y,im=np.unique(np.rint(C*4).astype(int),axis=0,return_inverse=True)
        def collapsed(law):
            x=np.bincount(im.ravel(),weights=law,minlength=len(Y));x=x/x.sum()
            return rng.multinomial(N,x,size=8192)
        ctl=collapsed(P)@(Y*.25)/N
        for hyp,prob in enumerate([P,Q]):
            X=collapsed(prob)
            a,b=(X@(Y*.25)/N).T
            common=2.326347874
            # The conservative LR cutoff 100 controls size at 1 percent.
            rat=[np.bincount(im.ravel(),weights=r,minlength=len(Y)) for r in [P,Q]]
            ll=X@np.log(rat[1]/rat[0])
            pfull=rng.multinomial(N,prob,size=8192)@np.log(Q/P)
            for label,test,critical in [('asym',(b-a)/s1,common),('sign',(ctl.mean(1)-a)/s2,common),('C_likelihood',ll,np.log(100)),('permutation_LR',pfull,np.log(100))]:
                event=test>critical;phat,lo,hi=wil(event)
                rows.append(dict(host=name,N=N,hyp=hyp,test=label,threshold=critical,reps=8192,num=int(event.sum()),p=phat,se=math.sqrt(phat*(1-phat)/8192),lo=lo,hi=hi))
    save('rg_paired',rows)
if __name__=='__main__':memrun();pairrun()
