"""T40a. Three real-space tags in the three translation sectors. No MC input."""
from cubic_grid import *
from photo_core import np,sp,expm_multiply,B,expm,full,perm,face,product
from scipy.sparse.linalg import cg
from itertools import permutations,combinations
from scipy.linalg import eigh
TS=[.001,.005,.01,.02,.05,.1,.2,.4,.8,1.,1.5,2.,3.,4.,6.,8.,10.]
SS=[.05,.2,1.,5.,20.,100.]
US=[0.,.25,.5,.75,1.]
def geom(l):
    def g(i,j):return (i%l)*l+j%l
    N=l*l
    bins=np.array([(i//l-i%l)%3 for i in range(N)])
    dd=np.array([[g(b//l-a//l,b%l-a%l) for b in range(N)] for a in range(N)])
    faces=[(u,(g(i,j) if u==1 else g(i+1,j+1),g(i+1,j),g(i,j+1))) for i,j in product(range(l),repeat=2) for u in (1,-1)]
    assert len(set(frozenset(f) for _,f in faces))==2*N
    return bins,dd,faces
def events(l,u):
    return [h for t,f in geom(l)[2] for h in face(f,0.,(1+t*u)/6.) if h[1]]
def prep(l):
    bins,d,faces=geom(l);N=l*l
    groups=[[] for a in range(N)]
    maps=[];ty=[]
    for u,f in faces:
        for seq in [f,f[::-1]]:
            for v in seq:groups[v].append(len(maps))
            maps.append(perm(N,seq));ty.append(u)
    h=np.array(groups);maps=np.array(maps);ty=np.array(ty)
    a,b=np.indices((N,N)).reshape(2,-1)
    k=np.concatenate([np.broadcast_to(h[0],(N*N,len(h[0]))),h[a],h[b]],axis=1)
    k.sort(axis=1)
    row,col=np.nonzero(np.diff(k,axis=1,prepend=-1)>0)
    ij=k[row,col];i=maps[ij,0];j=maps[ij,a[row]];z=maps[ij,b[row]]
    dest=d[i,j]*N+d[i,z]
    stay=np.bincount(row,minlength=N*N)
    Y=np.exp(2j*math.pi/3*bins[i]);W=B[bins]
    def gen(Q,V):
        A=sp.coo_matrix((V,(row,dest)),shape=(N*N,N*N)).tocsr()/6-sp.diags(np.bincount(row,weights=Q,minlength=N*N)/6)
        assert abs(A-A.conjugate().T).max()<1e-11
        return A
    blocks={}
    signs=np.array(list(product([1,-1],repeat=3)))
    for zz in (0,1):
        d1=np.ones(len(ij))
        phase=d1 if not zz else Y
        A=gen(d1,phase);V=gen(ty[ij],ty[ij]*phase)
        s=np.flatnonzero(signs.sum(1)%3==zz)
        E=np.exp(2j*math.pi/3*np.stack((bins[a],bins[b]),1)@signs[s,1:].T)
        blocks[zz]=(A,V,E*np.sqrt(N/27.),s)
    return blocks
def apply(A,x,Q):
    return expm_multiply(A*x,Q,traceA=x*A.diagonal().sum())
def fullmat(b,u,x):
    C=np.zeros((8,8),dtype=complex)
    for k,(A,V,E,s) in b.items():
        y=E.conj().T@apply(A+u*V,x,E)
        C[np.ix_(s,s)]=y
        if k==1:C[np.ix_(7-s,7-s)]=y.conj()
    P=np.array([[1,1],[1j,-1j]])/np.sqrt(2)
    U=np.kron(P,np.kron(P,P));H=U@C@U.conj().T
    assert np.max(abs(H.imag))<3e-8
    return H.real
def scalar(b):
    A,V,E,s=b[1]
    h=(E[:,0]-E[:,1])/np.sqrt(2)
    return A,V,h
P=np.eye(8).reshape(2,2,2,8)
Y=sum((P.transpose(*idx,3).reshape(8,8) for idx in permutations(range(3))))/6
Proj=np.eye(8)-Y
def checks(l,b):
    n=l*l//3;A,V,h=scalar(b)
    a2=np.linalg.norm(V@h)**2/(2*n)
    assert abs(a2-2.25)<1.e-8
    ret=[];cal=[]
    for x in [.03,.05,.1,.2,1.]:
        ref=fullmat(b,0,x) if l<=9 else None
        scalar0=np.vdot(h,apply(A,x,h)).real
        for u in [.5,1.]:
            bv=np.vdot(h,apply(A+u*V,x,h)).real-scalar0
            cal.append(dict(l=l,n=n,x=x,u=u,b=bv,cov=4*bv/3,skew=-4*bv))
            if l>9:continue
            T=fullmat(b,u,x)-ref
            trace=np.trace(T)
            swap=T.reshape([2]*6).swapaxes(0,1).reshape(8,8).trace()
            det=(trace-swap)/2
            sq=np.einsum('abbacc->',T.reshape([2]*6))
            area=det-.5*sq
            residual=max(abs(trace-4*bv),abs(det-2*bv),abs(area-4*bv/3),
                         np.max(abs(T-bv*Proj)),np.max(abs(T@Y)))
            ret.append(dict(l=l,x=x,u=u,b=bv,cube=trace,det=det,norm=sq,cov=area,
                            derivative=a2,error=residual))
            assert residual<3e-8,(l,u,x,ret[-1])
    return ret,cal
def solve(b,l):
    n=l*l//3;A,V,h=scalar(b)
    assert np.linalg.norm(A@h)>0
    rows=[];delay=[];k4=[];a0={};e0={}
    for u in US:
        G=A+u*V
        # eliminate constant and linear terms of the Rayleigh quotient before subtraction
        y=G@h
        q=y.copy();total=0.;step=.5
        for j in range(2,13):
            total+=step*np.vdot(y,q).real
            q=G@q;step*=1.e-4/(j+1)
        if u==0:k0=total
        else:
            best=(total-k0)/(u*u*n)
            assert abs(best-2.25)<.01
            k4.append(dict(l=l,u=u,normalized=best))
        for x in TS:
            a=np.vdot(h,apply(G,x,h)).real
            if u==0:a0[x]=a
            else:rows.append(dict(l=l,x=x,u=u,b=a-a0[x],normalized=(a-a0[x])/(n*x*x*u*u)))
        for sd in SS:
            H=sd*sp.eye(G.shape[0],format='csr')-G
            z,code=cg(H,h,rtol=2e-14,atol=0.)
            assert code==0
            a=sd*np.vdot(h,z).real
            err=np.linalg.norm(h)*np.linalg.norm(H@z-h)
            if u==0:e0[sd]=a,err,np.linalg.norm(V@z)
            else:
                val,er,c=e0[sd]
                delay.append(dict(l=l,s=sd,u=u,b=a-val,resid=err+er,witness=c))
    return rows,delay,k4
def local(l):
    bins,d,fs=geom(l);N=l*l
    v=np.zeros((N,2))
    for i in fs[0][1]:v[i]=B[bins[i]]
    a=(np.outer(v[:,0],v[:,1])-np.outer(v[:,1],v[:,0])).ravel()/np.sqrt(2)
    z=[]
    for u in [-1,0,1]:
        Q,L=full(N,events(l,u))
        for x in [.001,.02,.2]:
            r=a@expm_multiply(L*x,a)
            z.append(dict(l=l,x=x,u=u,slope=a@(L@a),local=r))
    return z
def small(l=3):
    bins,d,fs=geom(l);N=l*l
    states=[]
    for a in combinations(range(N),3):
        for b in combinations(sorted(set(range(N))-set(a)),3):
            v=np.full(N,2)
            v[list(a)]=0;v[list(b)]=1;states.append(v)
    states=np.array(states);p=3**np.arange(9)
    ix=np.full(3**9,-1,dtype=int);ix[states@p]=np.arange(len(states))
    y=np.eye(len(states))[ix[bins@p]]
    K=np.eye(3)[bins].T@np.eye(3)[states]
    _,keys=np.unique(K.reshape(-1,9),axis=0,return_inverse=True)
    Ms=(B.T@K@B).reshape(len(y),-1)
    gram=np.einsum('pa,pb,pc->pabc',Ms,Ms,Ms).reshape(-1,2,2,2,2,2,2)
    gram=gram.transpose(0,1,3,5,2,4,6).reshape(-1,8,8)
    res=[];bases={};arms={}
    bb=prep(l)
    for u in [0,1,-1,.5]:
        U=[];D=[];W=[]
        for f,w in events(3,u):
            X=ix[states[:,np.argsort(perm(9,f))]@p]
            U.extend(X);D.extend(range(len(y)));W.extend(np.full(len(y),w))
        L=sp.coo_matrix((W,(U,D)),shape=(len(y),len(y))).tocsr()
        L=L-sp.diags(np.array(L.sum(axis=0))[0])
        for x in TS:
            P=expm_multiply(x*L,y)
            R=np.bincount(keys.ravel(),weights=P)
            if not u:bases[x]=R
            if u==1:arms[x]=R
            if u==-1:assert abs(arms[x]-R).max()<3.e-10
            w=abs(np.einsum('p,pij->ij',P,gram)-fullmat(bb,u,x)).max()
            assert w<3e-8
            res.append(dict(l=l,u=u,x=x,states=len(y),tables=len(R),
                            h2=.5*np.square(np.sqrt(R)-np.sqrt(bases[x])).sum(),error=.5*np.minimum(R,bases[x]).sum(),check=w))
    return res
def run():
    c=[];d=[];e=[];g=[];a=[]
    for l in (3,6,9,12):
        b=prep(l);v,t=checks(l,b)
        c+=v;a+=t
        if l<12:
            r,q,w=solve(b,l)
            d+=r;e+=q;g+=w
        print(l, max([x['error'] for x in c]))
    save('operator',c);save('calibration',a);save('fixed',d);save('exponential',e);save('smallx',g)
    save('probe',local(6))
    small3=small();save('states',small3)
    summary=dict(group_error=max(x['check'] for x in small3),triple_error=max(x['error'] for x in c),
         early_error=max(abs(x['normalized']-2.25) for x in g),min_clip=min(x['b'] for x in e))
    for label,w,z in [('fixed',d,'x'),('expo',e,'s')]:
        v=[a['b'] for a in w];inc=[];slopes=[]
        for j in (3,6,9):
            for a0 in sorted({a[z] for a in w}):
                ys=[0]+[b['b'] for b in w if b['l']==j and b[z]==a0]
                iv=np.diff(ys);inc.extend(iv);slopes.extend(np.diff(iv/np.diff(np.square(US))))
        summary[label]=dict(min=min(v),max=max(v),sign_misses=sum(b< -3e-8 for b in v),
            unresolved=sum(abs(b)<=3e-8 for b in v),decreases=sum(b< -3e-8 for b in inc),
            concave=sum(b< -3e-8 for b in slopes))
    dump('operator_checks',summary);print(summary)
if __name__=='__main__':run()
