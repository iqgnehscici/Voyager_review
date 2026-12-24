"""Locked G18 stress. Direct signed and unsigned actions vs. local rank-one lift."""
from itertools import combinations as comb
from pathlib import Path
from functools import lru_cache
import csv, math, json, sys
import numpy as np
from scipy.linalg import helmert
from scipy.optimize import minimize
import mpmath as mp
from exchange import lift,lap,basis,incidence,pairs
R=Path('results/lift')
C=(1-2/np.sqrt(5))/2
U=(1-np.sqrt(2/3))/(1-np.sqrt(1/3))
def write(name,a):
    with (R/name).open("w",newline="") as f:
        h=csv.DictWriter(f,fieldnames=list(a[0]),lineterminator='\n')
        h.writeheader();h.writerows(a)
@lru_cache(None)
def projection(n):
    T=helmert(n).T
    i,j=pairs(n)
    a,b=pairs(n-1)
    Y=T[i[:,None],a]*T[j[:,None],b]-T[i[:,None],b]*T[j[:,None],a]
    return T,Y
@lru_cache(None)
def rep(n,k):
    sets=np.array(list(comb(range(n),k)))
    lookup=np.zeros((n,)*k,dtype=np.int32)
    lookup[tuple(sets.T)]=np.arange(len(sets))
    return sets,lookup
def action(n,edges,faces,k):
    X,J=rep(n,k);m=len(X);ids=np.arange(m)
    B=np.zeros((m,m));H=B.copy()
    for f,w in (*edges.items(),*faces.items()):
        if w==0:continue
        for d in ((1,) if len(f)==2 else (-1,1)):
            p=np.arange(n)
            p[list(f)]=np.roll(f,d)
            Y=p[X];Z=J[tuple(np.sort(Y,axis=1).T)]
            B[ids,ids]+=w; B[Z,ids]-=w
            if k==2:
                H[ids,ids]+=w;H[Z,ids]-=w*np.sign(Y[:,1]-Y[:,0])
    return B,H
@lru_cache(None)
def bas(n):
    e=list(comb(range(n),2));fs=list(comb(range(n),3))
    return e,fs,incidence(n,fs),basis(n,fs)
def mats(n,edges,faces):
    E,F,M,B=bas(n)
    w=np.array([edges.get(e,0.) for e in E])
    g=np.array([faces.get(f,0.) for f in F])
    v=w+M@g
    L=lap(n,v);H=lift(L)-6*(B*g)@B.T
    return L,H,dict(zip(E,v))
def high(n,edges,faces):
    # rational star basis. Generalized gap via Gram Cholesky, no near-zero subtraction.
    with mp.workdps(65):
        e,fs,M,B=bas(n)
        g=[mp.mpf(str(faces.get(f,0))) for f in fs]
        v=[mp.mpf(str(edges.get(f,0)))+sum(k for k,m in zip(g,M[i]) if m) for i,f in enumerate(e)]
        L=mp.zeros(n);H=mp.zeros(len(e))
        for w,(i,j) in zip(v,e):
            L[i,i]+=w;L[j,j]+=w;L[i,j]-=w;L[j,i]-=w
        for p,(i,j) in enumerate(e):
            for q,(a,b) in enumerate(e):
                H[p,q]=int(j==b)*L[i,a]+int(i==a)*L[j,b]-int(j==a)*L[i,b]-int(i==b)*L[j,a]
        for w,(i,j,k) in zip(g,fs):
            if w:
                B=[[e.index(x),s] for x,s in [((i,j),1),((i,k),-1),((j,k),1)]]
                for p,a in B:
                    for q,b in B:H[p,q]-=2*w*a*b
        T=mp.zeros(n,n-1);Y=mp.zeros(len(e),math.comb(n-1,2))
        for i in range(n-1):T[i,i]=1;T[n-1,i]=-1
        for t,(i,j) in enumerate(comb(range(n-1),2)):
            Y[e.index((i,j)),t]=1;Y[e.index((i,n-1)),t]=-1;Y[e.index((j,n-1)),t]=1
        def eig(A,V):
            Z=V*mp.cholesky(V.T*V).T**-1
            return mp.eigsy(Z.T*A*Z,eigvals_only=True)[0]
        a=eig(L,T);b=eig(H,Y)
        return [mp.nstr(y,42) for y in (a,b,b/a)]
def check(n,tag,edges,faces):
    T,Y=projection(n)
    L,H,w=mats(n,edges,faces)
    b2,d2=action(n,edges,faces,2);b0,_=action(n,w,{},2)
    err=lambda a,b:np.linalg.norm(a-b,ord='fro')/max(1,np.linalg.norm(b,ord='fro'))
    eh=err(H,d2)
    eb=err(b2,b0)
    e3=''
    if n<=10:e3=err(action(n,edges,faces,3)[0],action(n,w,{},3)[0])
    ev=np.linalg.eigvalsh(T.T@L@T);ea=np.linalg.eigvalsh(Y.T@H@Y)
    scale=ev[-1];a=ev[0];b=ea[0]
    flag=a/scale<1e-10 or b< -1e-10*scale or b<C*a or b<U*a-1e-6*a
    h=high(n,edges,faces) if flag else []
    rho=float(h[-1]) if h else b/a
    return dict(n=n,case=tag,edges=len(edges),faces=len(faces),site=a,area=b,relative=a/scale,ratio=rho,
                minres=float((b-C*a)/scale),pass_bound=int(rho>=C-1e-12),beats_bridge=int(rho<U-1e-6),
                lift=eh,binary2=eb,binary3=e3,check65='|'.join(h))
def cases(n,rng):
    yield 'path',{(j,j+1):1 for j in range(n-1)},{}
    yield 'overlap',{}, {(i,i+1,i+2):1 for i in range(n-2)}
    yield 'bowties',({(0,n-1):1e-4} if n%2==0 else {}),{(0,i,i+1):1 for i in range(1,n-1,2)}
    for x in (1e-6,1,1e6):
        f={(i,i+1,i+2):1 for i in range(0,n-2,3)}
        nodes=list(range(0,n-2,3))+list(range(3*len(f),n))
        e={tuple(sorted((i,j))):x for i,j in zip(nodes,nodes[1:]+nodes[:1])}
        yield f'bridged_{x:g}',e,f
    E,F,_,_=bas(n)
    if n%2:
        def cyc(f):
            a,b,c=f
            return max(b-a,c-b,n-c+a)<n/2
        yield 'tournament',{}, {f:(1. if cyc(f) else .000001) for f in F}
    for h in range(6):
        prob=(.02,.18,.6)[h//2]
        w=lambda:float(10**rng.uniform(-3,3))
        e={(int(rng.integers(i)),i):w() for i in range(1,n)}
        for edge in E:
            if rng.random()<prob/2:e[edge]=w()
        f={z:w() for z in F if rng.random()<prob}
        yield f'random{h}',e,f
def optim():
    n=4;T,Y=projection(4);E,F,*_=bas(n)
    X=[];Z=[]
    for e in E+F:
        l,h,_=mats(n,({e:1} if len(e)==2 else {}),({e:1} if len(e)==3 else {}))
        X.append(T.T@l@T);Z.append(Y.T@h@Y)
    X,Z=map(np.stack,(X,Z))
    rng=np.random.default_rng(904022)
    def fg(x):
        w=x*x
        val,U=np.linalg.eigh((w@X.reshape(10,9)).reshape(3,3))
        el,V=np.linalg.eigh((w@Z.reshape(10,9)).reshape(3,3))
        if val[0]<1e-8*val[-1]:return 1.,np.zeros_like(x)
        v=V[:,0];u=U[:,0];f=el[0]/val[0]
        return f, 2*x*(v@(Z@v).T-f*(u@(X@u).T))/val[0]
    out=[]
    for i in range(32):
        x=rng.normal(size=10)
        res=minimize(fg,x,jac=True,method='BFGS',options={'gtol':1e-9,'maxiter':500})
        w=res.x**2;w/=w.sum()
        z=check(4,f'fit_{i}',dict(zip(E,w[:6])),dict(zip(F,w[6:])))
        if z['ratio']<.46 and not z['check65']:z['check65']='|'.join(high(4,dict(zip(E,w[:6])),dict(zip(F,w[6:]))))
        out.append(dict(**z,it=res.nit,exit=int(res.status),weights='|'.join('%.17g'%q for q in w)))
    return out
def main():
    R.mkdir(exist_ok=True,parents=True)
    rng=np.random.default_rng(904021)
    a=[check(n,*case) for n in range(4,21) for case in cases(n,rng)]
    write('gap.csv',a)
    bridge=[]
    for s in range(-9,10):
        t=10.**s
        e={(0,3):t/2};f={(0,1,2):1/3}
        q=check(4,'bridge_'+str(s),e,f)
        la,lb,ratio=high(4,e,f)
        pred=.5*(1+t+np.sqrt((1+t)**2-8*t/3))/(1+t+np.sqrt((1+t)**2-4*t/3))
        bridge.append(dict(**q,ratio65=ratio,pred=pred,abs_error=abs(pred-float(ratio))))
    write('bridge.csv',bridge)
    z=optim();write('optimized.csv',z)
    out={}
    for tag,rows in zip(['scan','bridge','explore'],[a,bridge,z]):
        errors=[row[c] for row in rows for c in ['lift','binary2','binary3'] if row[c]!='']
        out[tag]=dict(count=len(rows),errors=max(errors),minrel=min(x['relative'] for x in rows),
                      smallest=min(x.get('ratio65') and float(x['ratio65']) or x['ratio'] for x in rows),
                      breach=sum(1-x['pass_bound'] for x in rows),below=sum(x['beats_bridge'] for x in rows),
                      error3=max(float(row['binary3']) for row in rows if row['binary3']!=''))
    out['bridge']['max_error']=max(x['abs_error'] for x in bridge)
    out['explore']['status0']=sum(x['exit']==0 for x in z)
    out['scan']['minima']=[min((x['ratio'],x['case']) for x in a if x['n']==i) for i in range(4,21)]
    print(out)
    (R/'gap.json').write_text(json.dumps(out,indent=1)+'\n')
    assert not any(out[q]['errors']>1e-11 or out[q]['breach'] for q in out)
if __name__=='__main__':main()
