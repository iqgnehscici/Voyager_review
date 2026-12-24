"""Post-lock sensitivity of a ratio exclusion to order errors. No new test or model fit.
Requires NumPy, full review vectors, limits.json and upper.json. See Proof-and-estimands.md.
"""
import numpy as np
from readout import *
from pathlib import Path
import csv
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from verify_panel import partition,star,pack,residual,distances
def necessary(q,a,m):
    assert m>=a>0.
    return (max(q-a,0.)/(math.sqrt(m*q)+math.sqrt(a*(q+m-a))))**2
def numerical_check():
    n=0
    for a in (1.,1.2,2.6):
        for m in (3.,8.,80.):
            for u in np.linspace(a,m,101):
                t=necessary(u,a,m)
                assert abs((math.sqrt(a*(1+t))+math.sqrt(m*t))**2-u)<1.e-12
                n+=1
    # Disjoint, private Bernoulli scores plus arbitrary shared shocks on an enumerable space.
    rnd=np.random.default_rng(23901)
    from itertools import product
    bits=np.array(list(product((0.,1.),repeat=6)))
    z=np.repeat(np.arange(3),2);n0=len(z);m0=np.bincount(z)
    i,j=np.triu_indices(n0,1);ix=z[i]!=z[j];i=i[ix];j=j[ix]
    lam=star(m0);M=m0.max()/lam
    def table(v):
        x=(v[:,i]>v[:,j]).astype(float)
        coeff=(np.eye(3)[z[i]]-np.eye(3)[z[j]])/n0
        y=x@coeff
        return x,2*y.var(axis=0).sum(),2*lam/n0*x.var(axis=0).sum()
    for _ in range(128):
        raw=bits*rnd.uniform(.1,.4,size=n0)+rnd.uniform(0,.5,size=n0)
        miss=rnd.normal(size=raw.shape)*rnd.uniform(0.,.5)
        x,w0,d0=table(raw);y,w,d=table(raw+miss)
        changes=lam/n0*np.mean((x-y)**2,axis=0).sum()
        assert w0<=d0+1e-12 and abs(d0-d)<=2*changes+1.e-12
        assert math.sqrt(w)<=math.sqrt(d+2*changes)+math.sqrt(2*M*changes)+1.e-12
        if d>0:assert 2*changes/d+1.e-12>=necessary(w/d,1.,M)
        close=abs(raw[:,i]-raw[:,j])<=(abs(miss[:,i])+abs(miss[:,j]))
        assert np.all((x==y)|close)
    print('Analytic inversions',n,'enumerated coupled examples',128,flush=True)
def run(tag):
    root=R/'review'/(tag+'-test')
    out=R/'sensitivity'/tag;out.mkdir(exist_ok=True,parents=True)
    transforms=[]
    for v in ['raw','group']:
        q=limit(tag,v);M=doc(folder(tag)/'upper.json')[v]['M']
        a=q['a1']if v=='raw'else 1.
        transforms.append(dict(view=v,Xi=q['Xi'],Xi_lower=q['lower'],ceiling=a,M=M,
                point_cost=necessary(q['Xi'],a,M),lower_cost=necessary(q['lower'],a,M)))
    def write(n,rows):
        with (out/n).open('w',newline='',encoding='utf-8')as f:
            a=csv.DictWriter(f,fieldnames=list(rows[0]))
            a.writeheader();a.writerows(rows)
    write('order-cost.csv',transforms)
    gaps=[];counts=[];scale=[]
    deltas=np.array([0.,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3,1e-2])
    D=[];den=[]
    for s in range(80):
        with np.load(root/f'all/structure-{s:03}.npz',allow_pickle=False)as f:
            x,L,u=f['x'],float(f['L']),f['u']
            c=partition(x,3,L);g=pack(x,L,c,distances(x,L))
            y=np.sqrt(residual(x,L,g,u))
            b=c[g[:,0]];w=star(np.bincount(b))/len(b)
            D.append(f['group_D'].mean());den.append(len(u))
            i,j=np.triu_indices(len(b),1)
            near=np.sort(np.abs(y[:,i[b[i]!=b[j]]]-y[:,j[b[i]!=b[j]]]).ravel())
            counts.append(np.searchsorted(near,2*deltas,side='right')*w/len(u))
            scale.append(np.median(y))
            gaps.append(near.min())
    assert sum(den)==1920
    rows=[]
    for delta,s in zip(deltas,np.sum(counts,axis=0)):
        rows.append(dict(delta=delta,empirical_upper_proxy=2*s/sum(D),
                         required_cost=transforms[1]['lower_cost'],min_gap=min(gaps),mean_median=np.mean(scale)))
    write('near-ties.csv',rows)
    print(tag,transforms,'near differences',[(q['delta'],round(q['empirical_upper_proxy'],7))for q in rows],flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O.')
    numerical_check()
    for t in sys.argv[1:]or den:run(t)
