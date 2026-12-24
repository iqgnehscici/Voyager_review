"""Small exchange networks. Column-origin convention. Edges are lexicographic.
Pair lift used to predict from single tracer means. Two independent comparators:
ordered tagged particles and direct full random permutations.
"""
from itertools import combinations,permutations
from functools import lru_cache
import numpy as np
from scipy.linalg import eigh,expm
from scipy.sparse import coo_matrix,eye as speye
from scipy.sparse.linalg import expm_multiply,spsolve
@lru_cache(None)
def pairs(n):
    return np.array(list(combinations(range(n),2)),int).T
def area(a,b):
    i,j=pairs(a.shape[0]);return a[i]*b[j]-a[j]*b[i]
def mult(P):
    i,j=pairs(P.shape[0])
    return P[i[:,None],i]*P[j[:,None],j]-P[i[:,None],j]*P[j[:,None],i]
def rates(n,edges,val=1):
    order=list(combinations(range(n),2)); w=np.zeros(len(order))
    if np.isscalar(val):val=[val]*len(edges)
    for e,v in zip(edges,val):
        a,b=map(int,e);w[order.index(tuple(sorted((a,b))))]=v
    return w
def lap(n,w):
    i,j=pairs(n)
    W=np.zeros((n,n)); W[i,j]=w;W[j,i]=w
    return np.diag(W.sum(0))-W
def lift(L):
    n=len(L);i,j=pairs(n);I=np.eye(n)
    return np.stack([area(L[:,a],I[:,b])+area(I[:,a],L[:,b]) for a,b in zip(i,j)],-1)
def basis(n,faces):
    U=[];I=np.eye(n)
    for i,j,k in faces:U.append(area(I[i]-I[k],I[j]-I[k])/np.sqrt(3))
    return np.array(U).T
def incidence(n,faces):
    a,b=pairs(n)
    return np.array([[i in f and j in f for f in faces] for i,j in zip(a,b)],float)
def zdir(bins):
    count=np.bincount(bins);N=len(bins)
    x,y,z=np.eye(3)[bins].T/count[:,None]
    return area(x-z,y-z)*np.sqrt(np.prod(count)/N)
def pnorm(bins):
    count=np.bincount(bins);return np.eye(len(count))[bins]/np.sqrt(count)
def coeffs(e,kind,arg):
    e=np.maximum(np.asarray(e),0.)
    if kind=='fixed':return np.exp(-arg*e)
    if kind=='exp':return 1/(1+e/arg)
    if kind=='sum':
        a,b=arg;return (a/(a+e))*(b/(b+e))
    if kind=='gamma':
        shape,s=arg;return np.exp(-shape*np.log1p(e/s))
    if kind=='logexp':
        a,b=arg;return np.log1p((b-a)/(a+e))/np.log(b/a)
    raise ValueError(kind)
def operator(A,kind,arg):
    e,V=eigh(A,driver='evd')
    return (V*coeffs(e,kind,arg))@V.T
def excess(n,w,faces,g,z,kind,arg):
    U=basis(n,faces)
    A=lift(lap(n,w));H=A-6*(U*np.asarray(g))@U.T
    return z.T@(operator(H,kind,arg)-operator(A,kind,arg))@z
def events(n,w,faces,g):
    """From actual permitted microscopic rates. No use of the exterior algebra."""
    events=[]
    for (i,j),rate in zip(combinations(range(n),2),w):
        rem=rate-sum(x for f,x in zip(faces,g) if i in f and j in f)
        assert rem>=-1.e-12, (i,j,rem)
        t=np.arange(n);t[i],t[j]=j,i
        if rem>0: events.append((t,rem))
    for f,x in zip(faces,g):
        assert x>=0
        if not x:continue
        for sign in (-1,1):
            t=np.arange(n)
            for l,a in enumerate(f): t[a]=f[(l+sign)%3]
            events.append((t,x))
    return events
@lru_cache(None)
def states(n):
    assert n<=7
    return np.array(list(permutations(range(n))))
@lru_cache(None)
def trans(n,movetuple):
    S=states(n)
    look={tuple(v):j for j,v in enumerate(S)}
    return np.array([look[tuple(v)] for v in np.asarray(movetuple)[S]])
def generator(n,w,faces,g,tagged=False):
    if tagged:
        # Ordered (distinct) labeled pair. Other labels are unobserved.
        x,y=np.where(~np.eye(n,dtype=bool));look=np.full((n,n),-1)
        look[x,y]=np.arange(len(x));m=len(x)
    else:m=len(states(n))
    cols=np.arange(m)
    rows=[];values=[];rate=0.
    for t,v in events(n,w,faces,g):
        row=look[t[x],t[y]] if tagged else trans(n,tuple(t))
        rows.append(row);values.append(np.full(m,v));rate+=v
    rows.append(cols);values.append(np.full(m,-rate))
    G=coo_matrix((np.hstack(values),(np.hstack(rows),np.tile(cols,len(rows)))),shape=(m,m)).tocsc()
    assert abs(G-G.T).max()<1e-12
    return G
def act(G,X,kind,arg):
    if kind=='fixed':return expm_multiply(G*arg,X)
    if kind=='exp':return spsolve(speye(G.shape[0],format='csc')-G/arg,X)
    if kind=='sum':return act(G,act(G,X,'exp',arg[1]),'exp',arg[0])
    return operator(-G.toarray(),kind,arg)@X
def full(n,w,faces,g,kind,arg,p=None):
    G=generator(n,w,faces,g)
    if p is None:p=np.zeros(G.shape[0]);p[0]=1
    p=act(G,p,kind,arg)
    assert p.min()>-1e-12 and abs(p.sum()-1)<1e-10,(p.min(),p.sum())
    p=np.maximum(p,0);return p/p.sum()
def tagged_second(n,w,faces,g,bins,kind,arg):
    """Ordered-pair contribution to E R² for one or several labellings.
    The identical single-site terms cancel between arms. No determinants.
    """
    G=generator(n,w,faces,g,True)
    x,y=np.where(~np.eye(n,dtype=bool))
    J=act(G,np.eye(len(x)),kind,arg)
    out=[]
    for b in np.asarray(bins).reshape(-1,n):
        prob=(b[:,None]==b[None,:])/np.bincount(b)[b]
        out.append(np.sum(J*prob[x[:,None],x]*prob[y[:,None],y]))
    return np.asarray(out)
def pmats(n):
    return np.eye(n)[states(n)].transpose(0,2,1)
def wedges(n):
    P=pmats(n)
    return np.stack([mult(p) for p in P])
def records(n,bins):
    S=states(n);bins=np.array(bins)
    B=pnorm(bins)
    F=B.T@pmats(n)@B
    R=(1./np.bincount(bins)[bins]*(bins[S]==bins)).sum(1)
    assert np.max(abs(np.trace(F,axis1=1,axis2=2)-R))<1.e-13
    return F,R,np.linalg.det(F)
def five():
    x,y,a,h,l=.53,.125,.25,.001,3.25
    return (5,np.array([x,x,y,y,x+a,h,l,l,h,y]),[(0,1,2),(0,3,4)],np.array([x,y]),np.array([0,1,2,1,2]))
def six():
    return (6,rates(6,['01','12','14','15','23','24','25']),[(1,2,4)],np.array([1.]),np.array([0,1,2,1,2,0]))
def four():
    return (4,np.array([15.,1.25,1,1,1,1]),[(0,1,2),(0,1,3)],np.ones(2),np.array([0,1,2,0]))
def one_rate(x):return np.array([x],float)
if __name__=='__main__':
    for n,w,faces,g,b in (four(),five(),six()):
        z=zdir(b);F,R,d=records(n,b)
        for style,arg in ([('fixed',1 if n==5 else .5)] if n!=6 else [('exp',.8),('sum',(1.,4.))]):
            p0=full(n,w,faces,0*g,style,arg)
            for gg in ([g] if n==6 else [g*[1,0],g*[0,1],g]):
                x=excess(n,w,faces,gg,z,style,arg)
                p=full(n,w,faces,gg,style,arg)
                xe=(p-p0)@d;xr=(p-p0)@(R**2)
                xt=tagged_second(n,w,faces,gg,b,style,arg)[0]-tagged_second(n,w,faces,0*gg,b,style,arg)[0]
                vd=sum([pp@(d*d)-(pp@d)**2 for pp in [p0,p]])
                print(n,gg,style,xe,xr,x,xt,'var',vd,'5se',np.ceil(25*vd/(x*x)))
                assert max(abs(x-v) for v in [xe,xr,xt])<1e-12

