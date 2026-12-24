"""Reconstruct the delay-selected G8 confidence calculations from independent scores.
The post-review views remain retrospective. No fixed-structure bootstrap over frames."""
import numpy as np,json,math
from fractions import Fraction
from collections import Counter
from pathlib import Path
import k3_tools as k
from pilot import csvout,g8ref
from scipy.spatial.distance import squareform
def run(t):
    f=g8ref(t);ids=f['id']
    prior_rows=json.loads(Path('data/replay/results/KA/inputs_G1.json').read_text())
    g=Counter(int(r['selected']) for r in prior_rows if r['T']==t)
    assert sum(g.values())==40
    nt=int(f['times'][0,1])
    pri=np.array([.95*(g[i-1]+2*g[i]+g[i+1])/160+.05/nt for i in range(nt)])
    assert abs(pri.sum()-1)<1.e-12
    cost=-np.log(pri[f['times'][:,0].astype(int)]).sum()
    lookup=squareform(np.arange(435))
    match=np.stack([np.random.default_rng([621492,int(t),int(i)]).permuted(np.broadcast_to(np.arange(30),(32,30)),axis=1).reshape(32,15,2) for i in ids])
    indices=lookup[match[...,0],match[...,1]]
    specs=json.loads(Path('data/replay/results/reserved/inference.json').read_text())[0 if t=='044' else 1]
    assert np.isclose(cost,specs['summary']['prior_cost'])
    h=f['h']
    qm=[]
    for row in h:
        tot=0
        for a in row:
            n=int(a.sum());count=(n*n-int(a@a))//2;gamma=n+sum(sorted(map(int,a))[-2:])-2
            tot+=Fraction(gamma*count,n*n)
        qm.append(tot)
    boundQ=math.ceil(max(qm));assert boundQ==specs['summary']['C']
    out=Path('results/G8')/t
    panels=[json.loads((out/f'{i}.json').read_text())['rows'] for i in ids]
    boundD=max(r[0]['B_D']for r in panels);assert boundD==specs['summary']['B']
    ans=[]
    for view in ['raw','cage','group']:
        arrays=[]
        for i in ids:
            with np.load(out/f'{i}.npz') as v:arrays.append(tuple(v[view+'_'+z]for z in ['W','D','Q']))
        W,D,Q=np.asarray(arrays).transpose(1,0,2)
        U=np.minimum(W,8192)
        for c,title in [(cost,'G1'),(len(ids)*math.log(nt),'uniform')]:
            for kind in (['Xi','F'] if view!='group' else ['Xi']):
                B=(boundD if kind=='Xi' else boundQ) if view!='group' else max(r[2]['B_D']for r in panels)
                z=D if kind=='Xi' else Q
                price=c+math.log(80)
                def accept(u):
                    fac=1/u if kind=='Xi' else 1-u
                    return k.log_evalue((fac*U-z)/B,indices)>price
                lo,hi=(1.e-8,30) if kind=='Xi' else (-10,1)
                assert accept(lo) and not accept(hi)
                for _ in range(44):
                    mid=(lo+hi)/2
                    if accept(mid):lo=mid
                    else:hi=mid
                if view=='raw':
                    old=specs['tests'][0 if kind=='Xi' else 1][title]
                    assert old['lo']-1.e-9<=lo<=old['hi']+1e-9,(t,title,kind,lo,old)
                ans.append(dict(state=t,view=view,charge=title,kind=kind,log_cost=c,cap=8192,threshold=80,lower=lo,clipped=int((W>8192).sum())))
                print(t,view,title,kind,round(lo,5))
    csvout(out/'delay.csv',ans)
if __name__=='__main__':
    run('044');run('056')
