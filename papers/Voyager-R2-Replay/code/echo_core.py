"""T38 fixed camera. Columns are sources. Time follows list order."""
from itertools import combinations, product, permutations
from pathlib import Path
import csv, json
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'/'echo'
OUT.mkdir(parents=True,exist_ok=True)
B=np.array([[2.,-1,-1],[0.,np.sqrt(3),-np.sqrt(3)]]).T/np.sqrt(6)
J=np.array([[0.,-1],[1,0.]])
def dump(file,a):
    (OUT/(file+'.json')).write_text(json.dumps(a,indent=2,default=lambda x:x.item())+'\n')
def save(file,rows):
    rows=list(rows)
    with (OUT/(file+'.csv')).open('w') as f:
        w=csv.DictWriter(f,list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def perm(N,r):
    d=np.arange(N)
    d[list(r)]=list(r[1:]+r[:1])
    return d
def spin(n,sign=1):
    return np.arange(3*n).reshape(n,3)[:,np.roll(np.arange(3),-sign)].ravel()
def make(n,w,g,edges,mis=False):
    # w[i,k] is the nominal swap rate on legs k,k+1
    w=np.broadcast_to(np.asarray(w).reshape(n,-1),(n,3))
    ev=[]
    for i in range(n):
        a=3*i
        ev.extend(((a+j,a+(j+1)%3),w[i,j]-g[i]) for j in range(3))
        ev.extend([((a,a+1,a+2),g[i]),((a,a+2,a+1),g[i])])
    for j,(a,b,c) in enumerate(edges):
        rel=[1,0,2] if mis and j%2==1 else range(3)
        ev.extend(((3*a+k,3*b+rel[k]),c) for k in range(3))
    assert all(x>=0 for _,x in ev)
    return [(r,v) for r,v in ev if v>0]
def lap(n,edges):
    G=np.zeros((n,n))
    for i,j,c in edges:
        G[i,j]+=c;G[j,i]+=c
        G[i,i]-=c;G[j,j]-=c
    return G
def twomat(G,w,g):
    # Ordinary basis u_i ^ v_j, row-major.
    n=len(G);L=sp.csr_matrix(G-np.diag(3*w))
    a=sp.kronsum(L,L,format='csr')
    X=np.arange(n)*(n+1)
    return a+sp.csr_matrix((6*g,(X,X)),shape=a.shape)
def coupled(n,parts):
    z=np.eye(n).ravel()
    v=np.eye(n)
    for dt,G,w,g in parts:
        z=expm_multiply(dt*twomat(G,w,g),z)
        v=expm(dt*(G-np.diag(3*w)))@v
    return z.sum()/n, np.square(v.sum(0)).sum()/n
def kron(N,ev):
    # Literal event action on antisymmetric arrays, no rank-two formula.
    Q=np.zeros((N,N));L=sp.csr_matrix((N*N,N*N))
    I=sp.eye(N,format='csr')
    for r,w in ev:
        d=perm(N,r)
        q=np.eye(N)[d].T-np.eye(N)
        Q+=q*w
        if len(r)>2:
            q=sp.csr_matrix(q);L=L+sp.kron(q,q,format='csr')*w
    return Q,sp.kronsum(sp.csr_matrix(Q),sp.csr_matrix(Q),format='csr')+L
def area(V):
    return V[:,0,None]*V[None,:,1]-V[:,1,None]*V[None,:,0]
def wedge(n,pieces,obs=None):
    N=3*n
    W=B[np.arange(N)%3 if obs is None else obs]
    P=np.eye(N); x=np.kron(np.eye(n),area(B)).ravel()
    for dt,ev in pieces:
        Q,L=kron(N,ev)
        x=expm_multiply(dt*L,x)
        P=expm(dt*Q)@P
    # contraction via trace of products of skew arrays
    Y=P.T@W
    F=(area(W).ravel()@x)/(2*n)
    U=np.sum(Y**2)/(2*n)
    D=np.linalg.det(np.einsum('ij,kjl->kil',B.T,Y.reshape(n,3,2))).mean()
    return np.array([F,U,D])
def torus(L,d,c):
    shape=(L,)*d
    return [(i,np.ravel_multi_index(tuple((x[j]+int(j==k))%L for j in range(d)),shape),c)
            for i,x in enumerate(np.ndindex(*shape)) for k in range(d)]
def clocks():
    allcases=[]
    def homogeneous(n,d,c,t,g,name):
        e=torus(n,d,c)
        N=n**d
        w=np.ones(N);h=np.full(N,g)
        p=[(t,make(N,w,h,e))]
        a,b=coupled(N,[(t,lap(N,e),w,h)])
        allcases.append(dict(name=name,n=N,kind='U',truth=('swap' if not g else 'turn'),
                             F=a,U=b,D=b,g=g,d=d,c=c,T=t,sets=[(p,p)]))
    for L,d,c,pfx in [(16,1,.25,'line16'),(64,1,.25,'line64'),(4,3,.4,'cube04'),(4,3,1.,'cube10')]:
        for g in ([0,.5,1] if L==16 else [0,1]):
            homogeneous(L,d,c,.4,g,pfx+'_'+str(int(10*g)))
    homogeneous(16,1,.25,3.2,1,'late')
    n=16
    for cls,mis,pfx in [(0,True,'twist_null'),(1,False,'aligned'),(1,True,'twist_alt')]:
        r=np.random.default_rng([621460,cls])
        S=[];exact=[]
        for j in range(4):
            p=[];parts=[]
            for k in range(2):
                w=r.uniform(.5,1.5,n) if cls else r.uniform(.2,1.4,(n,3))
                g=.8*w if cls else np.zeros(n)
                e=[(i,(i+1)%n,v) for i,v in enumerate(r.uniform(.05,.4,n))]
                p.append((.2,make(n,w,g,e,mis)))
                if not mis:parts.append((.2,lap(n,e),w,g))
            S.append((p,p))
            a=wedge(n,p)
            if not mis:
                assert np.max(abs(a[:2]-coupled(n,parts)))<2e-10
            if not cls:assert abs(a[0]-a[2])<2e-10 and a[0]<=a[1]+2e-10
            exact.append(a)
        for kind in ('UD' if mis else 'U'):
            f,u,d=np.mean(exact,axis=0)
            allcases.append(dict(name=pfx+'_'+kind,n=n,kind=kind,truth=('turn' if cls else 'swap'),
                                 F=f,U=u,D=d,g='',d=1,c='',T=.4,sets=S))
    ev=make(n,np.ones(n),np.zeros(n),[])
    allcases.append(dict(name='broken',n=n,kind='U',truth='invalid',F=np.exp(-.48),U=np.exp(-3*1.08),
                         D=np.exp(-3*1.08),g=0,d='',c='',T=.08,sets=[([(.08,ev)],[(1.,ev)])]))
    assert len(allcases)==16
    return allcases
if __name__=='__main__':
    import hashlib
    cs=clocks()
    with (OUT/'samples.in').open('w') as f:
        print(len(cs),512,4096,file=f)
        for k,z in enumerate(cs):
            print(k,z['n'],z['kind'],len(z['sets']),file=f)
            for p,q in z.pop('sets'):
                # F and reverse part only. C++ reuses F after the reverse.
                for pp in [p,q[::-1]]:
                    print(len(pp),file=f)
                    for dt,ev in pp:
                        print(dt,len(ev),file=f)
                        for r,a in ev:
                            print(len(r),*r,a,file=f)
            for j in range(512):
                print(int.from_bytes(hashlib.blake2b(f'621490,{k},{j}'.encode('ascii'),digest_size=8).digest(),'big'),file=f)
    save('cases',cs)
    for z in cs:print(z['name'],z['F'],z[z['kind']],z['F']-z[z['kind']])

