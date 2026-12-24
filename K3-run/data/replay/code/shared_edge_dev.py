"""Search for an obstruction to testing only the vertices of an edge budget."""
from cohort import np,F,bins,position,pairs,incidence,lap,lift,basis,product
from pathlib import Path
import json
def inputs(n,w,Z,rates):
    A=lift(lap(n,w));U=basis(n,F)
    out=[]
    for s in rates:
        M=np.linalg.solve(A+s*np.eye(len(A)),U)
        out.append((Z@M,U.T@M))
    return out
def ev(x,y,a,K):
    aa,bb=a.T
    return (x*aa**2+y*bb**2-x*y*(K[0,0]*bb**2+K[1,1]*aa**2-2*K[0,1]*aa*bb))/(1-x*K[0,0]-y*K[1,1]+x*y*np.linalg.det(K))
def calc(n,w,Z,ss):
    d1,d2=inputs(n,w,Z,ss)
    mm=incidence(n,F)
    p,q=6*np.where(mm,w[:,None],np.inf).min(0)
    cap=6*w[0];low=cap-q;high=p
    if low>=high:return
    def val(x,y):return ev(x,y,*d2)-ev(x,y,*d1)
    at=np.array([val(p,0),val(0,q),val(low,q),val(p,cap-high)])
    valid=np.nonzero(at.min(0)>1e-13)[0]
    if not len(valid):return
    xs=np.linspace(low,high,17)[1:-1]
    inside=np.stack([val(x,cap-x) for x in xs])
    best=np.maximum(0,np.minimum(at.min(0),-inside.min(0)))
    if best.max()<=1e-13:return
    j=np.argmax(best)
    return dict(y=int(j),best=float(best[j]),w=w.tolist(),n=n,ss=ss,vertices=at[:,j].tolist(),grid=inside[:,j].tolist(),lo=float(low),hi=float(high),cap=float(cap))
if __name__=='__main__':
    best=0;rng=np.random.default_rng(1374402)
    for n,jobs in [(4,5500),(5,7500),(6,5400),(7,2800),(8,1200)]:
        bins0=bins(n);Z=position(bins0);idx=pairs(n);mm=incidence(n,F).sum(1)>0
        for i in range(jobs):
            if i%3==1:w=rng.integers(1,8,len(idx[0])).astype(float)
            elif i%3==0:w=np.ones(len(idx[0]))
            else:w=2.**rng.uniform(-3,4,len(idx[0]))
            w*=mm|(rng.random(len(w))<.65)
            ss=[1.,4.] if i%2==0 else sorted(2**rng.uniform(-4,4,2))
            val=calc(n,w,Z,ss)
            if val and val['best']>best:
                best=val['best'];val['bins']=''.join(map(str,bins0[val['y']]))
                print(json.dumps(val),flush=True)
                Path('results/shared_dev.json').write_text(json.dumps(val,indent=2)+'\n')
        print('done',n,best,flush=True)
