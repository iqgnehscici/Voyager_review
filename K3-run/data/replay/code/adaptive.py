"""T23D. Studentization across unobserved deterministic calendars. Reference has no fitted inputs."""
from restarts import *
from gridlaw import direct,geom as grid
from functools import lru_cache
tricolor.OUT=Path('results/repeats')
cut=1.6448536
def ratio(rho):
    return 1-log(Q0*Q0+(1-Q0*Q0)*rho)/(2*log(Q0))
@lru_cache(None)
def llr(n,rho):
    ix=grid(n)[0]
    r=direct(Q0,0.,n).ravel()
    u=direct(Q0,ratio(rho),n).ravel()
    assert (r[ix]>0).all() and (u[ix]>0).all()
    z=np.zeros_like(r)
    z[ix]=np.log(u[ix]/r[ix]) if rho else 0.
    return z
def idx(K,n):return np.ravel_multi_index(tuple(K[:,:2,:2].reshape(-1,4).T),(n+1,)*4)
def pilot(n,L,j):
    rng=np.random.default_rng([53235,n,L,j])
    z=llr(n,j/sqrt(L))
    if not j:return 0.,1.
    a=np.empty(32768)
    for k in range(0,len(a),256):
        v=batch_counts(256*L,n,Q0,0.,rng)
        a[k:k+256]=z[idx(v,n)].reshape((256,L)).sum(1)
    return float(np.quantile(a,.95,method='inverted_cdf')),np.mean(a==np.quantile(a,.95,method='inverted_cdf'))
def test(n,L,j):
    rho=j/sqrt(L)
    rng=np.random.default_rng([53234,n,L,j])
    s=[];e=[];m=4096
    for b in range(m//256):
        x=batch_counts(256*L,n,Q0,ratio(rho) if j else 0.,rng)
        z=proj(x,n).reshape((256,L,4))
        s.extend(cent(z,3*n,3*n))
        if n==12:e.extend(llr(n,rho)[idx(x,n)].reshape((256,L)).sum(1))
    z=ndtr(sqrt(2)*j-cut)
    f=np.array(s)>cut
    row=dict(n=n,L=L,j=j,rho=rho,trials=m,**ci(f),target=z,error=abs(f.mean()-z))
    npcase={}
    if n==12:
        val,tie=pilot(n,L,j)
        r=np.random.default_rng([53235,n,L,j,1])
        a=[]
        for c in range(m//256):
            y=batch_counts(256*L,n,Q0,0.,r)
            a.extend(llr(n,rho)[idx(y,n)].reshape((256,L)).sum(1))
        a=np.array(a);e=np.array(e)
        bayes=.5*((a>0).mean()+(e<0).mean()+.5*((a==0).mean()+(e==0).mean()))
        npcase=dict(n=n,L=L,j=j,rho=rho,critical=val,ptie=tie,**ci(a>val,'size_'),
          **ci(e>val,'power_'),tie_null=np.mean(a==val),tie_alt=np.mean(e==val),
          student=f.mean(),Pe=bayes,limitPe=ndtr(-j/sqrt(2)))
    return row,npcase
def marked(n,j):
    # Two ordered distinct marks from N, exact 9 x 9 law from full mean and covariance.
    N=3*n;k=2;m=2048;L=round(j*j*(N-1)**2/2)
    rng=np.random.default_rng([53236,n,j])
    G=(N/9)**2+(N/9)*(2*Map[:,:2]@Map[:,:2].T-np.eye(9))
    p=G.ravel()/(N*(N-1))
    assert abs(p.sum()-1)<1e-12 and min(p)>=0
    z=((Map[:,None,:]+Map[None,:,:])*3/sqrt(k)).reshape((81,4))
    R=np.array([1,1,-1,-1])
    d=.5*((z*z)@R)
    assert np.max(abs(p@z))<1e-11 and abs(p@d-2/(N-1))<1e-11
    x=rng.multinomial(L,p,size=m).astype(float)/L
    gamma=(N-k)/(k*(N-1));mu=x@z
    center=(mu*mu)@R/2
    est=x@d-(1-gamma)*center
    inf=d-(1-gamma)*((mu*R)@z.T)
    var=np.sum(x*(inf-(x*inf).sum(1,keepdims=True))**2,axis=1)
    score=sqrt(L)*est/np.maximum(np.sqrt(var),L**(-1/8))
    b=ndtr(sqrt(2)*j-cut);f=score>cut
    ll=np.zeros_like(p)
    r=(N/9)**2+(N/9)*(Map@Map.T-np.eye(9))
    ll=np.log(p/(r.ravel()/(N*(N-1))))
    assert abs(np.dot(p,d)-2/(N-1))<1.e-12
    return dict(n=n,k=k,L=L,j=j,experiments=m,**ci(f),target=b,difference=f.mean()-b,
        alt_typeII_Bayes=np.mean((x@ll)<-1.e-12)+.5*np.mean(abs(x@ll)<=1.e-12))
def main():
    z=[];w=[]
    for n in (12,48,192):
        for L in (32,128,512):
            for j in range(4):
                a,b=test(n,L,j);z.append(a)
                if b:w.append(b)
            print(n,L,[round(v['rate'],4) for v in z[-4:]],flush=True)
    d=[marked(n,j) for n in (12,48,192) for j in range(1,4)]
    write('weak.csv',z);write('known.csv',w);write('sparse_student.csv',d)
    report('weak.json',dict(full=len(z),sparse=len(d),
         deviations=[a['error'] for a in z[-4:]],passed=sum(x['error']<=.045 for x in z[-4:]),
         finite=max(abs(x['difference']) for x in d)))
if __name__=='__main__':main()
