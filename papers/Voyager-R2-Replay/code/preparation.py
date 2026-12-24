"""Controlled preparation, exact finite subset chain and all-slice optimization per protocol 10."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import softmax,exprel
from itertools import combinations
import csv,json
from pathlib import Path
out=Path('results/echo');out.mkdir(exist_ok=True)
def ops(n,k,m):
    subsets=list(combinations(range(n),k));ix={s:j for j,s in enumerate(subsets)}
    s=np.array(subsets);E=list(combinations(range(n),2))
    maps=np.array([[ix[tuple(sorted(v if i==u else u if i==v else i for i in row))] for row in subsets] for u,v in E])
    op=np.eye(len(s))[maps]-np.eye(len(s))
    start=np.eye(len(s))[ix[tuple(range(k-1))+(m,)]]
    success=(s.max(1)<m).astype(float)
    return op,start,success,E

def propagation(weights,op,start,last):
    v,U=np.linalg.eigh(np.einsum('se,eij->sij',weights,op))
    P=(U*np.exp(v)[:,None,:])@U.transpose(0,2,1)
    K=np.exp(v[:,:,None])*exprel(v[:,None,:]-v[:,:,None])
    a=[start]
    for p in P:a.append(p@a[-1])
    y=last@a[-1]
    b=[last]
    for p in P[::-1]:b.append(p.T@b[-1])
    a=np.array(a[:-1]);b=np.array(b[-2::-1])
    v1=np.einsum('sji,sj->si',U,b)
    v2=np.einsum('sji,sj->si',U,a)
    grad=U@(K*v1[:,:,None]*v2[:,None,:])@U.transpose(0,2,1)
    return y,np.einsum('sij,eij->se',grad,op)
def series(n,k,m,B):
    d=m-k+1
    op,a,z,edges=ops(n,k,m);S=8
    def loss(u):
        t=B*softmax(u)
        y,grad=propagation(t.reshape(S,-1),op,a,z)
        q=grad.ravel()
        return -y,-t*(q-q@t/B)
    r=1-((1+np.exp(-2*B/d))/2)**d
    tw=np.zeros((S,len(edges)))
    for t in range(d):tw[t,edges.index((k-1+t,m))]=B/d
    y0=propagation(tw,op,a,z)[0]
    assert abs(y0-r)<1e-12
    res=[];rng=np.random.default_rng([620435,k,int(10*B)])
    for rep in range(24):
        u=rng.normal(size=tw.size)
        if rep==0:
            dr=rng.normal(size=tw.size);dr/=np.linalg.norm(dr)
            err=abs((loss(u+1e-5*dr)[0]-loss(u-1e-5*dr)[0])/2.e-5-loss(u)[1]@dr)
            assert err<1e-7
        val=minimize(loss,u,jac=True,method='L-BFGS-B',options=dict(gtol=1e-9,maxiter=300))
        res.append(dict(n=n,k=k,m=m,cost=B,trial=rep,achieved=-val.fun,target=r,difference=r+val.fun,explicit=y0,
            feedback=1-np.exp(-B),gradient=err,iterations=val.nit,success=int(val.success),stop=val.message))
        assert -val.fun<r+1e-12
    return res
if __name__=='__main__':
    rows=[];summary=[]
    for n,k,m in [(5,2,3),(6,3,5)]:
        for B in [.3,1.,4.]:
            reps=series(n,k,m,B)
            rows+=reps
            v=np.array([r['achieved'] for r in reps]);target=reps[0]['target']
            summary.append(dict(k=k,b=B,target=target,min=min(v),median=np.median(v),max=max(v),
                                converged=sum(r['success'] for r in reps),feedback=reps[0]['feedback']))
            print(summary[-1],flush=True)
    (out/'optim.json').write_text(json.dumps(summary,indent=2)+'\n')
    with (out/'optim.csv').open('w') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)

