"""Continuous weighted site profiles for development, not a validation set."""
import sys
from amplify import *
def assess(n,faces,W,g,Z,level):
    w,L,U,C,F=lifts(n,faces)
    A=np.einsum('ke,eab->kab',W,L)
    H=A[:,None,:,:]-np.einsum('kf,sf,fab->ksab',g,np.array([[0,0],[1,0],[0,1],[1,1]]),C)
    e,V=np.linalg.eigh(H)
    coeff=np.einsum('bi,bkij->bkj',Z,V)
    s=(coeff**2*np.exp(-e)).sum(axis=-1)
    X=s[:,1:]-s[:,:1]
    margin=np.minimum.reduce([X[:,0],X[:,1],-X[:,2]])
    if level in (1,2,3):
        c=(U@V[:,0])*coeff[:,0,None,:]
        a=c@np.exp(-(e[:,0]-e[:,0,:1])[:,:,None]*np.r_[0,np.geomspace(1e-4,1 if level==1 else 6,34)])
        signbad=(np.minimum(-a.min(axis=-1),a.max(axis=-1))).max(axis=-1).clip(min=0)
        margin-=signbad*(.2 if level==3 else .018)
    if level==4:
        margin=np.minimum.reduce([3*X[:,0],3*X[:,1],-X[:,2]])
    if level==5:
        margin=np.minimum.reduce([.5*X[:,0],.5*X[:,1],-X[:,2]])
    return X,margin
def mk4(X):
    theta,phi,a,b,r,s,t,u,v,w=X
    x=np.sin(theta)*np.cos(phi);y=np.sin(theta)*np.sin(phi);z=np.cos(theta)
    Z=np.stack([z,-y,x],axis=1)
    W=np.stack([a+b+r,a+s,b+t,a+u,b+v,w],axis=1)
    return W,np.stack([a,b],axis=1),Z
def mk5(X):
    x,y,a,b,s,t,rx,ry=X
    # Reflections 1 <-> 2, 3 <-> 4. Even and odd profiles.
    W,g=bow(a,b,s,t,x,x,y)
    C=helmert(5).T
    u=np.cos(rx)[:,None]*(np.array([4,-1,-1,-1,-1])/np.sqrt(20))+np.sin(rx)[:,None]*(np.array([0,1,1,-1,-1])/2)
    v=np.cos(ry)[:,None]*(np.array([0,1,-1,0,0])/np.sqrt(2))+np.sin(ry)[:,None]*(np.array([0,0,0,1,-1])/np.sqrt(2))
    return W,g,wedge(u@C,v@C)
def dev(n,levels,seed):
    if n==4:
        fun=mk4; bounds=[(0,np.pi)]*2+[(.004,2)]*2+[(0,8)]*6
        faces=[(0,1,2),(0,1,3)]
    else:
        fun=mk5;bounds=[(0,7),(0,1)]+[(.004,2)]*2+[(0,4)]*2+[(0,np.pi)]*2
        faces=[(0,1,2),(0,3,4)]
    rows=[]
    for level in levels:
        def score(a):
            return -assess(n,faces,*fun(a),level)[1]
        r=de(score,bounds,seed=seed,tol=1.e-7,maxiter=710,popsize=10,vectorized=True,polish=False,updating='deferred')
        W,g,Z=fun(r.x[:,None]);X,m=assess(n,faces,W,g,Z,level)
        rows.append(dict(level=level,n=n,angles=r.x.tolist(),W=W[0].tolist(),g=g[0].tolist(),Z=Z[0].tolist(),X=X[0].tolist(),obj=m[0]))
        print('n',n,level,np.round(r.x,5),np.round(X[0],9),m[0],flush=True)
        Path(f'results/profiles_{n}_{seed}.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':
    dev(int(sys.argv[1]),[0,1,2,3,4,5],int(sys.argv[2]))

