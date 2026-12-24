"""Selection accounting for G8. Does not access raw molecular coordinates."""
import math, json, csv
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from scipy.special import logsumexp
import numpy as np
import rank_cross as cr
from rank_cross import H,g
unit=g.C**2*H
cap=8192
armT=('044','056')
def prior(t,nt):
    rows=json.loads(Path('results/KA/inputs_G1.json').read_text())
    seen=[r for r in rows if r['T']==t]
    assert len(seen)==40 and all(r['n_grid']==nt for r in seen)
    counts=Counter(r['selected'] for r in seen)
    assert min(counts)>0 and max(counts)<nt-1
    x=[F(19,20*40*4)*(counts[j-1]+2*counts[j]+counts[j+1])+F(1,20*nt) for j in range(nt)]
    assert sum(x)==1 and min(x)>0
    return x
def pairing(t,s):
    g0=np.random.default_rng([621492,int(t),int(s)])
    x=np.array([g0.permutation(30).reshape(15,2) for _ in range(32)])
    assert (np.sort(x.reshape(32,30))==np.arange(30)).all()
    i,j=np.triu_indices(30,1);L=np.full((30,30),-1)
    L[i,j]=np.arange(len(i));L[j,i]=L[i,j]
    q=L[x[:,:,0],x[:,:,1]]
    assert q.min()>=0;return q
def load(arm,t):
    with np.load(f'results/{arm}/T{t}.npz',allow_pickle=False) as a:
        ids,h,l,times,W,K,A,B=[a[name] for name in ('id','h','l','times','W','K','A','B')]
    nt=int(times[0,1])
    assert np.all(times[:,1]==nt)
    assert W.shape==(len(ids),435) and np.all(h.sum(axis=2)==g.NS)
    D=np.zeros(W.shape,dtype=object);Q=D.copy()
    db=[];qb=[];bmax=F(0)
    for i in range(len(h)):
        dmax=qmax=F(0)
        for a,n in enumerate(g.NS):
            sizes=list(map(int,h[i,a]));alpha=int(l[i,a])
            assert alpha==cr.star(sizes)
            count=(n*n-sum(y*y for y in sizes))//2
            gamma=n+sum(sorted(sizes)[-2:])-2
            dmax+=F(alpha*count,H*n)
            qmax+=F(gamma*count,n*n)
            bmax=max(bmax,F(gamma*H,n*alpha))
            assert np.all(K[i,a]<=count)
            D[i]+=K[i,a].astype(object)*(unit//(H*n)*alpha)
            Q[i]+=(A[i,a]+B[i,a]-2*K[i,a]).astype(object)*(unit//(n*n))
        db.append(dmax);qb.append(qmax)
    L=[math.ceil(max(q))*unit for q in [db,qb]]
    assert 0<=D.min()<=D.max()<=L[0] and 0<=Q.min()<=Q.max()<=L[1]
    info=prior(t,nt)
    pr=[info[int(j)] for j in times[:,0]]
    M=np.array([pairing(t,s) for s in ids])
    def select(x):return x[np.arange(len(x))[:,None,None],M]
    U=W.astype(object)*H
    limited=np.minimum(U,cap*unit)
    pairs=[(select(limited),select(Z),l,cap*unit) for Z,l in zip([D,Q],L)]
    summary=dict(t=t,nstarts=len(ids),time_min=float(min(times[:,2])),time_max=float(max(times[:,2])),
        first=int(min(times[:,0])),last=int(max(times[:,0])),prior_cost=-sum(math.log(p) for p in pr),
        n_clipped=int(np.sum(U>cap*unit)),B=L[0]//unit,C=L[1]//unit,b=float(bmax),W=float(U.mean()/unit),
        Q=float(Q.mean()/unit),D=float(D.mean()/unit),Xi=float(U.sum()/D.sum()),F=float(1-Q.sum()/U.sum()))
    rows=[dict(T=t,id=int(s),j=int(t0[0]),nt=nt,time=float(t0[2]),prior=str(p),
               W=float(w.mean()/unit),Q=float(q.mean()/unit),D=float(d.mean()/unit),Xi=float(w.sum()/d.sum()),
               net4=float(1-q.sum()/w.sum())) for s,t0,p,w,q,d in zip(ids,times,pr,U,Q,D)]
    return pairs,pr,nt,summary,rows
def gain(inp,f):
    s,z,L,cap=inp
    arg=(float(f)*s.astype(float)-z.astype(float))/L
    with np.errstate(divide="ignore"):
        y=np.log1p(arg[:,:,:,None]*(np.array(g.BETS)/20))
    return logsumexp(y.sum(axis=2),axis=1)-math.log(s.shape[1])
def pilot():
    from scipy.special import ndtr
    root=Path("results/pilot")
    output=[]
    for t in armT:
        inp,pr,nt,sm,_=load('pilot',t)
        tests=[]
        for name,which,f in [('X2',0,F(1,2)),('X1.1',0,F(10,11)),('X1',0,F(1)),
                ('Fhalf',1,F(1,2)),('F2/3',1,F(1,3)),('F3/4',1,F(1,4))]:
            logs=gain(inp[which],f)
            charge=np.log(np.array([float(p) for p in pr]))
            g1=logs[:,-1]+charge
            mean=float(g1.mean());sd=float(g1.std(ddof=1))
            stat=dict(name=name,per_start=mean,sd=sd,uniform=float(np.mean(logs[:,-1])-math.log(nt)))
            for s in [32,40]:
                stat[f'plug_in_{s}']=float(ndtr((s*mean-math.log(4*80))/(sd*math.sqrt(s))))
            tests.append(stat)
        output.append(dict(summary=sm,curves=tests))
    (root/'development.json').write_text(json.dumps(output,indent=2)+'\n')
    for r in output:
        print(r['summary'])
        for m in r['curves']:
            print(m['name'],*(round(y,4) for y in list(m.values())[1:]))
if __name__=='__main__':pilot()

