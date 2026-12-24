"""Area coefficient from the initial coordinates. No later time and no observed displacement is used."""
import numpy as np
from scipy.special import betainc
from scipy.spatial import cKDTree
from orbit_kernel import PERM,SGN,EPS,SIG
def coeffs(r,typ,smooth):
    # f(r) = b(s)r, s=r^2/sigma^2, D_2=factor for rr^T in the Jacobian
    sig2=SIG[typ]**2
    s=np.sum(r*r,axis=1)/sig2
    q=s**-3
    u=q**2-q-.4**6*(.4**6-1)
    du=(-6*q**2+3*q)/s
    d2=(42*q**2-12*q)/s**2
    d3=(-336*q**2+60*q)/s**3
    if smooth:
        y=np.clip((s-4.)/2.25,0,1)
        x=y*(1-y); z=1-2*y
        a0=betainc(7,7,1-y)
        a1=-12012*x**6/2.25
        a2=-12012*6*x**5*z/2.25**2
        a3=-12012*6*(5*x**4*z*z-2*x**5)/2.25**3
        u,du,d2,d3=u*a0,du*a0+u*a1,d2*a0+2*du*a1+u*a2,d3*a0+3*d2*a1+3*du*a2+u*a3
    b=-8*EPS[typ]/sig2
    return 4*EPS[typ]*u,b*du,2*b*d2/sig2,4*b*d3/sig2**2
def interactions(x,h,L,smooth):
    i,j=cKDTree(x%L,boxsize=L).query_pairs(2.5,output_type='ndarray').T
    r=x[i]-x[j]
    r-=L*np.rint(r/L)
    typ=h[i]+h[j]
    use=(r*r).sum(-1)<6.25*SIG[typ]**2
    return i[use],j[use],r[use],*coeffs(r[use],typ[use],smooth)
def forcecheck(x,h,L,smooth):
    i,j,r,en,b,c,d=interactions(x,h,L,smooth)
    F=np.zeros(x.shape)
    np.add.at(F,i,r*b[:,None]);np.add.at(F,j,-r*b[:,None])
    return en.sum(),F
def H(r,c,d,v,w):
    def dot(a,b):return (a*b).sum(-1,keepdims=True)
    return (dot(v,w)*r+dot(r,v)*w+dot(r,w)*v)*c[:,None]+d[:,None]*dot(r,v)*dot(r,w)*r
def direct(x,h,L,src,v,smooth):
    """Full jerk/Hessian contraction vs independent oriented 2-form. Compare at each site."""
    i,j,r,en,b,c,d=interactions(x,h,L,smooth)
    def J(t):
        w=t[i]-t[j]
        f=b[:,None]*w+c[:,None]*r*(w*r).sum(-1,keepdims=True)
        ret=np.zeros(x.shape)
        np.add.at(ret,i,f);np.add.at(ret,j,-f)
        return ret
    idx=np.full(len(x),-1);idx[src]=np.arange(3)
    # Terms with j outside src cancel in the alternating mean at a nonsource.
    a=(idx[i]<0)&(idx[j]>=0)
    q=(idx[j]<0)&(idx[i]>=0)
    I=np.r_[i[a],j[q]];Jj=np.r_[j[a],i[q]]
    R=np.concatenate([r[a],-r[q]],axis=0)
    C=np.r_[c[a],c[q]];D=np.r_[d[a],d[q]]
    Vs=np.repeat(v[None],6,axis=0);Vs[:,src]=v[src][PERM]
    jerks=np.array([J(t) for t in Vs])
    first=(jerks-jerks.mean(axis=0))/6
    val=np.zeros_like(x)
    for w,t,u in zip(SGN,Vs,jerks):
        np.add.at(val,I,w*H(R,C,D,t[I]-t[Jj],u[I]-u[Jj])/(6*180))
    # D_{il}, D_{jl} use only the three changed velocities and geometry.
    X=np.zeros((len(x),3,3,3))
    for k in range(3):
        jj=src[k]
        Hx=x-x[jj];Hx-=L*np.rint(Hx/L)
        r2=(Hx*Hx).sum(-1)
        m=(r2>0)&(r2<6.25*SIG[h+h[jj]]**2)
        y=Hx[m]
        _,u,z,_=coeffs(y,h[m]+h[jj],smooth)
        X[m,k]=u[:,None,None]*np.eye(3)+z[:,None,None]*y[:,:,None]*y[:,None,:]
    A,B=v[src[:2]]-v[src[2]]
    area=np.zeros_like(x)
    for k in range(3):
        T=X[I,k]-X[Jj,k]
        orient=(idx[Jj]+1)%3==k
        signed=orient.astype(int)-(((idx[Jj]+2)%3==k).astype(int))
        t=(H(R,C,D,A,T@B)-H(R,C,D,B,T@A))*signed[:,None]
        np.add.at(area,I,t/(6*180))
    assert np.linalg.norm(val-area) < 1.e-10*max(1,np.linalg.norm(area))
    return area,first,float(np.linalg.norm(val-area))

