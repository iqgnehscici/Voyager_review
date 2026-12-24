"""T38a. Enumerate full endpoint laws, independently propagate subsets, oriented pairs and tags."""
from echo_core import *
from functools import lru_cache
from math import factorial
@lru_cache(None)
def perms(N):
    return np.array(list(permutations(range(N))))
@lru_cache(None)
def codes(N):
    a=np.full(N**N,-1,dtype=np.int32)
    a[perms(N)@(N**np.arange(N))]=np.arange(factorial(N))
    return a
@lru_cache(None)
def action(N,r):
    x=perm(N,r)
    return codes(N)[x[perms(N)]@(N**np.arange(N))]
def operator(N,ev,mode):
    if mode=='all':
        d=factorial(N)
        return sum((sp.csr_matrix((np.full(d,w),(action(N,r),np.arange(d))),shape=(d,d)) for r,w in ev),
                   sp.csr_matrix((d,d)))-sum(w for _,w in ev)*sp.eye(d,format='csr')
    D=2**N if mode=='binary' else N*(N-1)//2 if mode=='wedge' else N
    Q=np.zeros((D,D));ID=np.arange(D)
    pairs=list(combinations(range(N),2))
    for r,w in ev:
        x=perm(N,r)
        if mode=='binary':
            y=sum(((ID>>i)&1)<<x[i] for i in range(N))
            Q[y,ID]+=w
        elif mode=='wedge':
            for a,(i,j) in enumerate(pairs):
                b=pairs.index(tuple(sorted([x[i],x[j]])))
                Q[b,a]+=w*(1 if x[i]<x[j] else -1)
        else:Q[x,ID]+=w
        Q[ID,ID]-=w
    return Q
def direct(N,p):
    e=np.zeros(factorial(N));e[0]=1
    for dt,Q in p:
        if Q is None:continue
        if dt=='mid':e[Q]=e.copy()
        else:e=expm_multiply(dt*Q,e)
    return e
def K(r,obs,col):
    # e_perm sends site i to r[i]. Build the table by summing 0/1 products.
    return np.eye(3)[obs[r]].transpose(0,2,1)@np.eye(3)[col]
def calfunc(obs):
    n=len(obs)//3;N=3*n;s=perms(N);Fs=[]
    for sh in product(range(3),repeat=n):
        H=K(s,obs,(np.arange(N)+np.repeat(sh,3))%3)
        Fs.append(np.linalg.det(B.T@H@B)/n)
    F=np.array(Fs)
    M=B.T@K(s,obs,obs)@B
    U=M.trace(axis1=1,axis2=2)/(2*n)
    D=np.einsum('ij,kij->k',J,M)/(np.sqrt(3)*n)
    return F.mean(0),U,D,(F**2).mean(0)
def hull():
    N=3;P=perms(N);e=np.eye(6)[0]
    q=h=1/np.sqrt(3.)
    pure=direct(N,[(1.,operator(N,make(1,np.array([-np.log(q)/3]),np.array([-np.log(q)/6]),[]),'all'))])
    tags=np.eye(3)[P].transpose(0,2,1)
    Ucal=calfunc(np.arange(3))[1]
    # exact conjugation by averaging rotations and reflections
    C=np.zeros((6,6))
    for i,x in enumerate(P):
        for y in P:
            C[codes(N)[y[x[np.argsort(y)]]@(N**np.arange(N))],i]+=1./6
    F=calfunc(np.arange(3))[0];lst=[]
    for eta in (0.,.01):
        data=[]
        for size in [0,1,3]:
            p=e.copy()
            for k in range(size):
                new=np.zeros_like(e)
                new[action(3,(k,(k+1)%3))]=p
                p=.5*((1+eta)*p+(1-eta)*new)
            T=np.einsum('a,aji->ji',p,tags)
            g=B.T@T@B
            data.append(((C@p)@Ucal,(C@p)@F,np.sum(g*g)/2,C@p))
        m,H,V,laws=zip(*data)
        a=np.linalg.solve([m,H,np.ones(3)],[q,h,1])
        law=a@np.array(laws)
        binary=0.
        for i in range(8):
            z=np.array([sum(((i>>j)&1)<<r[j] for j in range(3)) for r in P])
            binary=max(binary,np.max(abs(np.bincount(z,weights=law-pure,minlength=8))))
        diff=max(abs(law-pure)); assert min(a)>0 and max(diff,binary)<2e-10
        if not eta:assert max(abs(np.array(m)-[1,.5,-1/16]))<2e-10
        lst.append(dict(survive=eta,m=list(m),h=list(H),weights=a.tolist(),U_null=a@V,U_alt=q*q,
                        all_error=diff,binary_error=binary,laws=[law.tolist(),pure.tolist()]))
    return lst
def vec(A):
    return np.array([np.linalg.det(A[[i,j]]) for i,j in combinations(range(len(A)),2)])
def six():
    N=6;n=2
    bins=[np.arange(N)%3]*2;bins[1]=bins[1][[0,3,2,1,4,5]]
    funcs=[calfunc(o) for o in bins]
    mom=[max(f[3]) for f in funcs]
    assert max(mom)<=2-1/n+2e-10
    out=[]
    for j in range(12):
        rng=np.random.default_rng(621380+j);ps=[[],[]];err=0.
        for k in range(3):
            rates=dict(zip(combinations(range(N),2),rng.uniform(.08,.6,15)))
            gs=rng.uniform(.02,.07,2)
            for z in range(2):
                ev=[((i,l),w-z*gs[i//3]*(i//3==l//3)) for (i,l),w in rates.items()]
                if z:ev+= [(r,g) for a,g in zip([0,3],gs) for r in ((a,a+1,a+2),(a,a+2,a+1))]
                ps[z].append((.2,ev))
            err=max(err,np.max(abs(operator(N,ps[0][-1][1],'binary')-operator(N,ps[1][-1][1],'binary'))))
        for z,p in enumerate(ps):
            f=[(dt,operator(N,ev,'all')) for dt,ev in p]
            P=np.eye(6);A=np.eye(15)
            for dt,ev in p:
                P=expm(dt*operator(N,ev,'tag'))@P
                A=expm(dt*operator(N,ev,'wedge'))@A
            a=direct(N,f)
            u=direct(N,f[::-1]+f)
            turns=[]
            for sign in [1,-1]:
                s=spin(n,sign)
                y=codes(N)[s[perms(N)]@(N**np.arange(N))]
                turns.append(direct(N,f[::-1]+[('mid',y)]+f))
            for cam,(obs,(f1,u1,d1,_)) in enumerate(zip(bins,funcs)):
                F=f1@a;U=u1@u
                D=d1@turns[0];Dm=-d1@turns[1]
                W=B[obs];V=P.T@W
                S=np.kron(np.eye(n),B)
                inp=vec(S[:,:2])+vec(S[:,2:])
                d0=vec(V)@inp/n
                r=max(err,abs(U-np.sum(V**2)/(2*n)),abs(D-d0),abs(D-Dm),
                      abs(F-vec(W)@A@inp/n),max(abs(wedge(n,p,obs)-[F,U,D])))
                if not z:r=max(r,abs(F-D),F-U)
                assert r<2e-10
                out.append(dict(seed=621380+j,alt=z,mis=cam,F=F,U=U,D=D,Dneg=Dm,dFD=F-D,
                                dFU=F-U,binary=err,maximum_residual=r))
    return mom,out
def connected():
    rows=[]
    for n in (2,3,4,7):
        N=3*n;r=np.random.default_rng(621420+n)
        parts=[];ps=[]
        for k in range(2):
            w=r.uniform(.4,1.3,n);g=r.uniform(.15,.85,n)*w
            edges=[(i,j,r.uniform(.02,.4)) for i,j in combinations(range(n),2)]
            G=lap(n,edges);L=G-3*np.diag(w)
            parts.append((.3,G,w,g));ps.append((.3,make(n,w,g,edges)))
            E,V=np.linalg.eigh(L)
            Z=V[:,:,None]*V[:,None,:]
            Z=Z.reshape(n,-1)
            for s in [.05,.5,2.]:
                K=(Z/(s-E[:,None]-E[None,:]).ravel()[None,:])@Z.T
                A=twomat(G,w,g).toarray();X=np.arange(n)*(n+1)
                H=np.linalg.inv(s*np.eye(n*n)-A)
                R=np.linalg.solve(np.eye(n)-6*K*g,K)
                Q,L2=kron(N,ps[-1][1])
                Juv=np.kron(np.eye(n),B)
                # orthonormal ordered-array embedding of u_i ^ v_j
                Vuv=np.array([area(Juv[:,[2*i,2*j+1]]).ravel()/np.sqrt(2) for i in range(n) for j in range(n)]).T
                leak=np.max(abs(L2@Vuv-Vuv@A))
                eps=max(np.max(abs(H[np.ix_(X,X)]-R)),leak)
                assert eps<2e-10
                rows.append(dict(n=n,k=k,laplace=s,Kerr=eps,sector=leak,rank=int(np.linalg.matrix_rank(A-twomat(G,w,np.zeros(n)).toarray()))))
        f,u=coupled(n,parts);r=wedge(n,ps)
        assert f>u and max(abs(r-[f,u,u]))<2e-10
        for z in rows:
            if z['n']==n:z.update(F=f,U=u,diff=f-u,dualerr=max(abs(r-[f,u,u])))
    return rows
def rivals():
    # A Poisson clock switched off after each ringing, second enabled by first.
    # First phase swaps 01 with prob 1/2, second swaps 12 iff enabled, with prob 3/4.
    R=np.eye(3)[perm(3,(0,1))].T
    S=np.eye(3)[perm(3,(1,2))].T
    P=np.eye(3)*.5+.125*R+.375*S@R
    A=B.T@P@B
    F=.5-.125+.375
    fw=dict(F=F,D=np.linalg.det(A),U=np.sum(A*A)/2)
    assert F>max(fw['U'],fw['D'])
    return dict(feedback=fw,unfaithful=dict(F=np.exp(-.48),U=np.exp(-3.24)))
if __name__=='__main__':
    hu=hull();u,s=six();a=connected();save('audit6',s);save('connected',a)
    test=dict(hull=hu,second=u,maximum_error=max(z['maximum_residual'] for z in s),
              positive_count=sum(z['dFD']>1e-10 for z in s if z['alt']),
              negative_count=sum(z['dFD']< -1e-10 for z in s if z['alt']),
              max_dual=max(z['dualerr'] for z in a),max_R=max(z['Kerr'] for z in a),
              largest_strict_null=max(-z['dFU'] for z in s if not z['alt']),rivals=rivals())
    dump('checks',test);print(test)

