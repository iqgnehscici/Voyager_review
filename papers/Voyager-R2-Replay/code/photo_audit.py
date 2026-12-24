"""T39a. Full group, compressed second moments, bracket integral and arithmetic."""
from photo_core import *
from echo_audit import operator, direct, perms, K
from collections import Counter
from math import prod
def det(a):
    if len(a)==1:return int(a[0,0])
    return sum((-1)**j*int(a[0,j])*det(np.delete(a[1:],j,axis=1)) for j in range(len(a)))
def words():
    rows=[]
    col=np.arange(6)%3
    f=(0,1,2)
    def table(rs):
        d=np.arange(6)
        for r in rs:d=perm(6,r)[d]
        return np.bincount(col[d]*3+col,minlength=9).reshape(3,3)-2*np.eye(3,dtype=int)
    vs=np.eye(3,dtype=int)*3-1
    def project(a):
        y=3*np.diag(a)-a.trace()
        return next((i,s) for i in range(3) for s in (1,-1) if np.array_equal(s*vs[i],y))
    E=[table([tuple(sorted({0,1,2}-{i}))]) for i in range(3)]
    for i,h in enumerate(E):assert project(h)==(i,1)
    assert abs(det(np.array([h[:2,:2].ravel() for h in E+[table([f])]])))==1
    for m in (1,2):
        for share in combinations(f,m):
            g=tuple(i if i in share else i+3 for i in f)
            for rev in (0,1):
                a,b=(g,f) if rev else (f,g)
                vectors=[table([a]),table([a[::-1]])]
                cls=Counter()
                for x,y in product((1,-1),repeat=2):
                    h=table([a[::x],b[::y]])
                    i,s=project(h);cls[i,s]+=1
                    assert (s>0)==(i in share)
                    assert (s>0)==((x==y)==(m==1))
                    vectors.append(h)
                for i in f:
                    assert cls[i,1 if i in share else -1]==(2 if (i in share)==(m==1) else 1)
                M=np.array([h[:2,:2].ravel() for h in vectors])
                minors=[det(M[list(z)]) for z in combinations(range(6),4)]
                assert max(abs(k) for k in minors)>0
                rows.append(dict(share=''.join(map(str,share)),reverse=rev,mins=' '.join(map(str,minors)),
                                 gcd=math.gcd(*minors),nonzero=sum(v!=0 for v in minors)))
    save('minors',rows)
def cluster(Z):
    # exact 3x3 complete positivity via first pivot with smallest cross correlation product
    n=int(round(Z.sum()/3))
    d=np.sqrt(Z.diagonal());C=Z/np.outer(d,d)
    j,k=np.unravel_index((C-np.eye(3)).argmax(),(3,3));i=3-j-k
    p=np.array([i,j,k])
    U=np.linalg.cholesky(Z[p][:,p])[np.argsort(p)]
    assert U.min()>-1.e-12
    X=U*U.sum(axis=0)
    assert np.max(abs(X.sum(axis=1)-n))<1.e-10
    Y=np.floor(X).astype(int)
    for t in range(3):Y[t,np.argsort(Y[t]-X[t])[:n-Y[t].sum()]]+=1
    def power(t):return np.outer(t,t)/t.sum() if t.sum() else np.zeros((3,3))
    err=abs(sum(map(power,X.T))-Z).max()
    var=sum(abs(a-b).sum() for a,b in zip(X.T,Y.T))
    change=abs(sum(map(power,Y.T))-Z).max()
    assert change<=var+1e-11 and (Y.sum(axis=1)==n).all()
    return err,change
def bracket(cals,p,col):
    N=len(col)
    F=np.eye(3)[col];f=basis()
    # conditional expected scores have weights S_future^T F G
    m=np.zeros(5)
    z=np.kron(F,F)
    nodes,w=np.polynomial.legendre.leggauss(30)
    for j,ev in enumerate(cals):
        a,b=p[j];b=b.toarray()
        R=F
        for c,_ in reversed(p[j+1:]):R=expm(c).T@R
        u,V=np.linalg.eigh(b)
        for node,wi in zip(nodes,w):
            s=(node+1)*.5
            C=(V@(np.exp(s*u)[:,None]*(V.T@z))).reshape(N,N,3,3)
            G=(expm((1-s)*a).T@R)@f
            dif=np.array([G[:,perm(N,r)]-G for r,_ in ev])
            wgt=np.array([x for _,x in ev])
            m+=.5*wi*np.einsum('kaiu,kajv,ijuv,k->a',dif,dif,C,wgt,optimize=True)
        z=expm(b)@z
    return m
def overlap(fs,x):
    v=np.zeros(6);h=np.zeros((6,6))
    for f,w in zip(fs,x):
        v[list(f)]+=w
        for i,j in combinations(sorted(f),2):h[i,j]+=w
    direct=sum(a*b for f,a in zip(fs,x) for g,b in zip(fs,x) if f!=g and not set(f).isdisjoint(g))
    return abs(direct-v@v+np.sum(h*h))
def check6():
    rows=[];col=np.arange(6)%3;fs=list(product((0,3),(1,4),(2,5)))
    T=K(perms(6),col,col)
    G=np.einsum('hij,aij->ha',basis(),T)
    for nseg,lo in ((1,622390),(3,622490)):
        for seed in range(lo,lo+16):
            gen=np.random.default_rng(seed)
            draws=[(gen.uniform(.01,.30,8),gen.uniform(0,1,8)) for _ in range(nseg)]
            oe=max(overlap(fs,x) for x,_ in draws)
            for model in ('swap','mixed','turn'):
                cal=[sum((face(f,(th if model=='mixed' else float(model=='swap')),w) for f,w,th in zip(fs,x,t)),[]) for x,t in draws]
                p=[full(6,ev) for ev in cal]
                prob=direct(6,[(1.,operator(6,ev,'all')) for ev in cal])
                Z,u=pair(p,col)
                if model=='swap':Z0=Z;Q0=np.array([operator(6,ev,'binary') for ev in cal])
                err=max(abs(Z-np.einsum('i,ijk->jk',prob,T)).max(),abs(Z-Z0).max(),
                        abs(np.array([operator(6,ev,'binary') for ev in cal])-Q0).max(),abs(prob.sum()-1),oe)
                mu=G@prob;v=G**2@prob-mu**2
                err=max(err,abs(u['D']-6-mu[0]),abs(u['A']-3*np.sum((G[2:]**2)@prob)),
                        abs(u['J2']-v[1]-mu[1]**2),abs(u['varD']-v[0]))
                if seed-lo in (0,1,4,7,15):
                    be=abs(bracket(cal,p,col)-v).max()
                    err=max(err,be)
                else:be=''
                ce=rc=''
                if nseg==1:
                    ce,rc=cluster(Z);err=max(err,ce,abs(Z-Z.T).max())
                if model=='swap':
                    err=max(err,abs(u['areaerr']),-u['biasgap'])
                    if nseg==1:err=max(err,-u['gap'])
                assert err<3e-9,(seed,model,err)
                rows.append(dict(nseg=nseg,seed=seed,model=model,err=err,integral=be,cluster=ce,rounding=rc,overlap=oe,**u))
    save('six',rows)
    return rows
def blindunit():
    res=[]
    col=np.arange(6)%3
    for i in range(3):
        for blind in (0,1):
            fs=[(0,1,2),tuple(j if blind and i==j else j+3 for j in range(3))]
            for x in (.0001,.01,.05,.2,.5):
                Z,a=pair([full(6,sum((face(f,0,x) for f in fs),[]))],col)
                pred=(np.eye(3)[i]-1/3)*3*blind
                r=Z.diagonal()-Z.trace()/3
                if x==.0001:assert max(abs(r/x**2-pred))<.003
                if not blind:assert np.linalg.norm(r)<3e-10
                res.append(dict(shared=i,blind=blind,x=x,r2=r[i]/(x*x),variance=a['A']/3-r@r,**a))
    save('units',res)
if __name__=='__main__':
    words();res=check6();blindunit()
    out=dict(cases=len(res),maxerr=max(z['err'] for z in res),maxround=max(z['rounding'] or 0 for z in res),groups={})
    for k,v in product((1,3),('swap','mixed','turn')):
        rows=[z for z in res if z['nseg']==k and z['model']==v]
        out['groups'][f'{k}_{v}']=dict(min_gap=min(z['gap'] for z in rows),
            fails_steady=sum(z['gap']<-3e-9 for z in rows),fails_area=sum(z['biasgap']<-3e-9 for z in rows),
            maxJ=max(abs(z['J']) for z in rows))
    dump('finite',out);print(out)
