"""All permutations, all color images, exact witnesses and full-state tests."""
from core import *
import independent as ind, sympy as sy, scipy.sparse.linalg as spl
from math import comb,factorial
def modularrank(A,p=65521):
    A=np.array(A,dtype=np.int64)%p;k=0
    for j in range(A.shape[1]):
        I=np.flatnonzero(A[k:,j])
        if not len(I):continue
        i=I[0]+k;A[[k,i]]=A[[i,k]]
        A[k,j:]=(A[k,j:]*pow(int(A[k,j:][0]),-1,p))%p
        L=I[1:]+k
        if len(L):A[L,j:]=(A[L,j:]-A[L,j:j+1]*A[k:k+1,j:])%p
        k+=1
    return k
def tableaudim(n,q):
    # permutation image dimension via Schur-Weyl. Independent exact upper check.
    def partitions(k,x):
        if not k:yield ();return
        for j in range(min(k,x),0,-1):
            for a in partitions(k-j,j):yield (j,)+a
    dims=[]
    for a in partitions(n,n):
        if len(a)>q:continue
        denom=math.prod(w-j+sum(z>j for z in a[i+1:]) for i,w in enumerate(a) for j in range(w))
        dims.append(factorial(n)//denom)
    return sum(x*x for x in dims)-1
def enum(n):
    P=list(it.permutations(range(n)));lookup={p:i for i,p in enumerate(P)}
    M=np.array(P)
    c=[]
    for p in P:
        seen=set();a=0
        for i in range(n):
            if i in seen:continue
            a+=1
            while i not in seen:seen.add(i);i=p[i]
        c.append(a)
    idx=np.array([[lookup[tuple(p)] for p in np.argsort(m)[M]] for m in M])
    H=np.array(list(it.product(range(2),repeat=n)))
    forbidden=np.array([max(np.sum(H[:,m]!=H,axis=1))>=4 for m in M])
    allowed=np.flatnonzero(~forbidden)[1:]
    assert np.array_equal(forbidden,(M!=M[0]).sum(axis=1)>=4)
    out=dict(n=n,total_nonidentity=len(P)-1,excluded=int(forbidden.sum()),survivors=len(allowed))
    for q in [2,3]:
        t=q**np.array(c,dtype=np.int64)
        # exact Frobenius Gram of the image columns I-P using permutation relative cycles
        gram=t[idx]+q**n-t[:,None]-t[None,:]
        rank=modularrank(gram[1:,1:])
        red=gram[np.ix_(allowed,allowed)]
        rankred=modularrank(red)
        assert rank==tableaudim(n,q)
        null=len(allowed)-rankred
        assert null==(comb(n,3) if q==2 else 0)
        # independent upper bound for restricted rank from exact integral kernel columns
        for triad in it.combinations(range(n),3):
            hs=[lookup[tuple(event(n,e))] for e in edges(triad)]
            cs=[lookup[tuple(event(n,t))] for t in (triad,triad[::-1])]
            col=gram[:,hs].sum(1)-gram[:,cs].sum(1)
            assert bool(np.any(col))==(q==3)
        out.update({f'rank_{q}':rank,f'linear_null_{q}':len(P)-1-rank,
                    f'positive_face_dimension_{q}':null,f'allowed_rank_{q}':rankred})
    return out
def local():
    # rational ordered pair compression. F columns have squared norm 2.
    records=[]
    for e in [(0,1),(0,3),(0,1,3),(0,3,4)]:
        n=max(2,max(e))+1; t=(0,1,2);F=sy.Matrix(ind.split(n).astype(int))
        def term(x):
            Q=ind.pairmat(n,{f:1 for f in edges(x)},{} if len(x)==2 else {x:1})
            return F.T*sy.Matrix(Q.astype(int))*F/2
        H=term(t)+term(e)
        u=sy.Matrix([1 if a in [(0,1),(1,2)] else -1 if a==(0,2) else 0 for a in pairs(n)])
        z,params=H.gauss_jordan_solve(u); z=z.subs({a:0 for a in params})
        const=sy.Integer(3)/(u.dot(z))
        assert H*z==u and term(t)*u==sy.zeros(len(u),1)
        records.append(dict(event=e,dimension=len(u),rank=H.rank(),constant=str(const),leakage=str(u.dot(H*u)/3),
                            solution=list(map(str,z)),basis=pairs(n),H=np.array(H,dtype=int).tolist()))
    dump('rational_local',records)
    return [i['constant'] for i in records]
def schur(F,J):
    Q=la.null_space(J.T)
    return J.T@F@J-(J.T@F@Q)@inv(Q.T@F@Q)@(Q.T@F@J)
def full(n):
    rng=np.random.default_rng(seed+n)
    w={e:float(x) for e,x in zip(pairs(n),rng.uniform(.6,1.2,len(pairs(n))))}
    g={t:rng.uniform(.2,.85)*min(w[e] for e in edges(t))/(n-2) for t in tri(n,w)}
    A,H,C=matrix(n,w,g);L=lap(n,w); yr=clocks(w,g);Z=bd(n,list(g))/np.sqrt(3)
    pair=ind.pairmat(n,w,g);base=ind.pairmat(n,w,{})
    F=ind.split(n)/np.sqrt(2)
    st,S=ind.law(n,w,g,'group');sb,Sb=ind.law(n,w,{},'group')
    x,X=ind.law(n,w,g,'colors',2);_,X0=ind.law(n,w,{},'colors',2)
    y,Y=ind.law(n,w,g,'colors',3);_,Y0=ind.law(n,w,{},'colors',3)
    errors=dict(ordered=maxabs(F.T@pair@F-H),reference=maxabs(F.T@base@F-A),
                symmetric=maxabs(base-pair-F@C@F.T),binary=maxabs((X-X0).toarray()),leakage=maxabs(np.diag(Z.T@H@Z)-yr[2]))
    # Three colors reconstructed solely from image chain, no group trajectory.
    r=np.array(y)
    contrast=la.null_space(np.ones((1,3)))*np.sqrt(3)
    f,k=contrast[r,0],contrast[r,1]
    i,j=ij(n);h=.19
    U=np.column_stack((f,(f[:,i]*k[:,j]-f[:,j]*k[:,i])/np.sqrt(2)))
    K=(U.T@spl.expm_multiply(-h*Y,U))/len(U)
    Lhat=Lsym(K[:n,:n],lambda x:-np.log(x)/h)
    Hhat=Lsym(K[n:,n:],lambda x:-np.log(x)/h)
    Chat=lift(Lhat)-Hhat
    errors['reconstruct_L']=maxabs(Lhat-L);errors['reconstruct_H']=maxabs(Hhat-H)
    errors['reconstruct_g']=max(abs(Chat[pairs(n).index((i,j)),pairs(n).index((j,k))]/2-v) for (i,j,k),v in g.items())
    # Three-frame probabilities for every binary state tuple by conditional kernels
    times=[.19,.47];e1,e2=[la.expm(-h*X.toarray()) for h in times];f1,f2=[la.expm(-h*X0.toarray()) for h in times]
    errors['words']=maxabs(np.einsum('ij,jk->ijk',e2,e1)-np.einsum('ij,jk->ijk',f2,f1))/len(x)
    pgs=[np.eye(n),blocks(n,np.array_split(np.arange(n),3)),blocks(n,np.array_split(np.arange(n),2))]
    for h in [.1,.75,3.0]:
        for shutter in [False,True]:
            hand=(lambda Z:inv(np.eye(len(Z))+h*Z)) if shutter else (lambda Z:la.expm(-h*Z))
            W=hand(H)-hand(A)
            for B in pgs:
                J=wedge(B)
                vals=[ind.groupmom(st,z,h,B@B.T,shutter) for z in (S,Sb)]
                gap=vals[0][1]-vals[1][1]
                for tag,err in [('mass',max(a[2] for a in vals)),('mean',abs(vals[0][0]-vals[1][0])),('var_'+('exp' if shutter else 'fixed'),abs(gap-np.trace(J.T@W@J)))]:
                    errors[tag]=max(errors.get(tag,0),err)
    T=np.eye(len(H))+H*.73;J=wedge(pgs[1]);G=inv(T); M=schur(T,J)
    errors['schur']=maxabs(M-inv(J.T@G@J))
    sub=np.array([[1,0],[0,1],[0,1]])*np.sqrt((pgs[1]**2>0).sum(0)[:,None]);sub=sub/la.norm(sub,axis=0)
    errors['nested']=maxabs(schur(M,wedge(sub))-schur(T,J@wedge(sub)))
    errors['timestep']=maxabs(G@inv(2*np.eye(len(G))-G)-inv(np.eye(len(H))+1.46*H))
    assert max(errors.values())<2.e-11 and maxabs((Y-Y0).toarray())>0
    return dict(n=n,noncomm=la.norm(A@C-C@A),color3_gap=maxabs((Y-Y0).toarray()),**errors)
if __name__=='__main__':
    print('local',local(),flush=True)
    a=[];b=[]
    for n in range(3,7):
        a.append(enum(n));b.append(full(n));print(a[-1],b[-1],flush=True)
    save('enumeration',a);save('group_audit',b)
