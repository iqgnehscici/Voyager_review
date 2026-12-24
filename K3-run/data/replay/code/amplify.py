"""Development only. Maximize margins, never use these cases to estimate out-of-sample performance."""
import sys
import numpy as np
from scipy.optimize import differential_evolution as de
from discovery import *
def evaluate(n,kind,part,W,g,level=0):
    faces=[(0,1,2), (0,1,3) if kind=='edge' else (0,3,4)]
    w,L,U,C,F=lifts(n,faces)
    Z,P=hardprofiles(n,w);z=Z[P.index(part)]
    A=np.einsum('ke,eab->kab',W,L)
    H=A[:,None,:,:]-np.einsum('kf,sf,fab->ksab',g,np.array([[0,0],[1,0],[0,1],[1,1]]),C)
    e,V=np.linalg.eigh(H)
    coeff=(z@V)
    s=(coeff**2*np.exp(-e)).sum(axis=-1)
    X=s[:,1:]-s[:,:1]
    margin=np.minimum.reduce([X[:,0],X[:,1],-X[:,2]])
    if level:
        c=(U@V[:,0])*coeff[:,0,None,:]
        a=c@np.exp(-(e[:,0]-e[:,0,:1])[:,:,None]*np.r_[0,np.geomspace(1e-4,1 if level==1 else 20,25)])
        signbad=(np.minimum(-a.min(axis=-1),a.max(axis=-1))).max(axis=-1).clip(min=0)
        margin-=signbad*.01
    return X,margin
def optimize(tag,fun,n,kind,part,bounds,modes=(0,),seed=11):
    rows=[]
    for level in modes:
        def score(vec):
            W,g=fun(*vec)
            X,val=evaluate(n,kind,part,W,g,level)
            return -val
        r=de(score,bounds,seed=seed,tol=1.e-8,maxiter=450,vectorized=True,polish=False,updating='deferred',popsize=9)
        W,g=fun(*r.x[:,None])
        X,m=evaluate(n,kind,part,W,g,level)
        rows.append(dict(tag=tag,level=level,n=n,kind=kind,part=part,opt=r.x.tolist(),W=W[0].tolist(),g=g[0].tolist(),X=X[0].tolist(),obj=m[0]))
        print(tag,level, np.round(r.x,6),np.round(X[0],11),m[0],flush=True)
    Path('results/opt_'+tag+'.json').write_text(json.dumps(rows,indent=2)+'\n')
def bow(x,y,a,b,l,r,h):
    z=x*0
    return np.stack([x,x,y,y,x+a,z+h,l,r,z+h,y+b],axis=-1),np.stack([x,y],axis=-1)
def run():
    optimize('sym',lambda x,l:bow(x,x,0,0,l,l,0),5,'site','01212',[(.03,1.9),(.1,14)])
    optimize('asym',lambda x,y,l:bow(x,y,0,0,l,l,0),5,'site','01212',[(.03,1.9)]*2+[(.1,14)])
    optimize('many',bow,5,'site','01212',[(.03,1.9)]*2+[(0,1)]*2+[(.1,14)]*2+[(0,.1)],(0,1))
    def eigen(W,a,r,g,h):
        z=W*0
        return np.stack([W+g+h,g+h*r+a*g,h,g+h*r,h,h],axis=1),np.stack([g,h],axis=1)
    optimize('eigen',eigen,4,'edge','0120',[(0,10),(.001,2),(0,1),(.01,2),(.01,2)],(0,2))
    def edge4(x,y,a,b,c,d,e,f):
        return np.stack([x+y+a,x+b,y+c,x+d,y+e,f],axis=1),np.stack([x,y],axis=1)
    optimize('edge4',edge4,4,'edge','0120',[(.005,2)]*2+[(0,10)]+[(0,1)]*5,(0,1,2))
    def edge5(x,y,a,b,c,d,e,f,g,h):
        z=x*0
        return np.stack([x+y+a,x+b,y+c,z,x+d,y+e,f,g,h,z],axis=1),np.stack([x,y],axis=1)
    optimize('edge5',edge5,5,'edge','01021',[(.005,5)]*2+[(0,1)]*4+[(0,10),(0,5),(0,3),(0,1)],(0,1,2))
if __name__=='__main__':run()

