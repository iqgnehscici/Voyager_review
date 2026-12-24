"""G18. Programmed route experiment. The later row/column construction is different."""
import csv, json, hashlib
from pathlib import Path
from math import comb,sqrt
from statistics import NormalDist
import numpy as np
from mixed_four import score,F
OUT=Path('results/lift')
def permute(g,m,n):return g.permuted(np.broadcast_to(np.arange(n),(m,n)),axis=1)
def sense(x):
    a,b,c=x[...,0],x[...,1],x[...,2]
    return np.sign((b-a)*(c-b)*(c-a))
def batch(N,k,g,n):
    m=N//3
    destinations=permute(g,n,N).reshape(n,m,3)
    if k:
        c=destinations//m; rain=(sense(c)!=0)
        fine=(destinations%m)//(m//3)
        t=(fine==np.arange(m)[None,:,None]//(m//3)).sum(2)
        active=rain & ((g.random((n,m))<.5) if k==2 else True)
        target=np.where(t>=2,1,-1)
        # input is uniform on ordered triples. One transposition supplies a two-to-one map.
        a,b=np.where(active & (sense(c)!=target))
        tmp=destinations[a,b,0].copy()
        destinations[a,b,0]=destinations[a,b,1];destinations[a,b,1]=tmp
        assert np.array_equal(sense(destinations//m)[active],target[active])
    X=destinations.transpose((0,2,1)).reshape(n,N)
    if k==3:X=np.take_along_axis(permute(g,n,N),X,axis=1)
    assert np.all(np.sort(X,axis=1)==np.arange(N))
    keep=g.random(X.shape)<.85 if k==4 else np.ones_like(X,dtype=bool)
    return X,keep
def statistics(X,keep,b):
    n,N=X.shape;s=N//b
    idx=(np.arange(n)[:,None]*b+X//s)*b+np.arange(N)[None,:]//s
    F=np.bincount(idx[keep],minlength=n*b*b).reshape((n,b,b))/s
    V=F-F.mean(axis=1,keepdims=True)
    W=V-V.mean(axis=2,keepdims=True)
    h=np.trace(W,axis1=1,axis2=2)
    Z=.5*(h*h-np.einsum('tij,tji->t',W,W))*(N-1)/(b-1)
    H=(np.trace(F,axis1=1,axis2=2)-1)**2*(N-1)/(b-1)-1
    return Z,H
def cell(N,k,L=8192):
    m=N//3
    g=np.random.default_rng([904022,N,k]);pieces=[]
    for t in range(0,L,128):
        X,keep=batch(N,k,g,min(128,L-t))
        pieces.append(np.column_stack([*statistics(X,keep,3),*statistics(X,keep,9),
                        X[:,0]<m,(X[:,0]<m)&(X[:,1]<m)]))
    a=np.vstack(pieces);sd=a.std(axis=0,ddof=1);mean=a.mean(axis=0)
    se=sd/sqrt(L)
    z=NormalDist().inv_cdf(1-.05/(2*50));z0=NormalDist().inv_cdf(1-.05/(2*40))
    r=[];u=[]
    for i,b in ((0,3),(2,9)):
        base=(m*m/comb(N,3))*(-13/27 if b==3 else 1)*(N-1)/(b-1)
        target=base*[0,1,.5,0,.85**2][k]
        sd0=sqrt(comb(b-1,2)/comb(N-1,2))*(N-1)/(b-1)
        r.append(dict(N=N,arm=k,b=b,L=L,target=target,mean=mean[i],sd=sd[i],sd0=sd0,
                      ratio=sd[i]/sd0,se=se[i],level=z,lo=mean[i]-z*se[i],hi=mean[i]+z*se[i],
                      cover=int(abs(mean[i]-target)<=z*se[i]),sign=int(np.sign(target)*mean[i]>z*se[i]),
                      trace=(mean[i+1] if k!=4 else ''),trace_se=(se[i+1] if k!=4 else '')))
    if k!=4:
        for i,p in [(4,1/3),(5,m*(m-1)/(N*(N-1)))]:
            t=(mean[i]-p)/sqrt(p*(1-p)/L)
            u.append(dict(N=N,arm=k,L=L,order=i-3,rate=mean[i],target=p,z=t,max_z=z0,cover=int(abs(t)<=z0)))
    return r,u
def write(name,a):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(a[0]),lineterminator='\n')
        w.writeheader();w.writerows(a)
def main():
    OUT.mkdir(exist_ok=True,parents=True)
    r=[];u=[]
    for N in (9,27,81,243,729):
        for k in range(5):
            a,b=cell(N,k)
            r+=a;u+=b
    write('routed.csv',r);write('routed_binary.csv',u)
    o={str(k):[sum(x[j] for x in r if x['arm']==k) for j in ['cover','sign']] for k in range(5)}
    o['outside']=[(x['N'],x['arm'],x['b']) for x in r if not x['cover']]
    o['ratio']=[min(x['ratio'] for x in r if x['arm']==1),max(x['ratio'] for x in r if x['arm']==1)]
    o['control']=sum(x['cover'] for x in u)
    o['pilot4']=score(F(1,64),F(1,4))['TV_binary']
    o['lift4']={'N':256,'upper_one_site_tv':o['pilot4'],'two_from_one_group_same_output_cell':0,
                'uniform_null':(64-1)/(256-1)}
    print(o)
    (OUT/'routing.json').write_text(json.dumps(o,indent=1)+'\n')
if __name__=='__main__':main()
