"""Independent arithmetic cross-check for G7 portable array -> bounds.
Uses direct Decimal products (no polynomial code, no rank imports).
Run only after the sealed decision pipeline. No changes to decisions.
"""
from pathlib import Path
import math,json,csv
from functools import lru_cache
from decimal import Decimal as D,getcontext
import numpy as np
from itertools import combinations
getcontext().prec=50
root=Path("results/step")
primary=json.loads((root/'decision.json').read_text())
curves=list(csv.DictReader((root/'curve.csv').open()))
cross=list(combinations(range(12),2))
rho=[D(1)/4,D(1)/2,D(9)/10,D(1)]
caps=D(2*4096)
samples={};checked=0
errors=[]
def close(a,b):
    deviation=abs(D(str(a))-D(str(b)))/max(D("1e-80"),abs(D(str(a))))
    assert deviation<D("2e-13"),(a,b)
    errors.append(deviation)
for code in ('04685','056'):
    with np.load(root/f'T{code}.npz',allow_pickle=False) as f:
        names=f['id'];W=f['W'];K=f['K'];sizes=f['counts'];star=f['stars'];steps=f['steps']
    B=[];panels=[]
    for i,name in enumerate(names):
        Ns=[int(sum(z)) for z in sizes[i]]
        assert Ns==[3277,819]
        scale=D(math.lcm(*Ns)**2)
        lam=[D(int(j))/D(10**6) for j in star[i]]
        B.append(sum(y*D(sum(int(u)*int(v) for u,v in combinations(h,2)))/n
                     for y,n,h in zip(lam,Ns,sizes[i])))
        prng=np.random.Generator(np.random.PCG64([621423,int(code),int(name),2]))
        match=[]
        for a in range(32):
            p=prng.permutation(12).tolist()
            match.append([cross.index(tuple(sorted(p[j:j+2]))) for j in range(0,12,2)])
        panels.append(match)
    horizon=[(-1,-1)]+[(a,int(h)) for a in (0,1) for h in steps]
    for l,(arm,step) in enumerate(horizon):
        table=[]
        for i,name in enumerate(names):
            table.append([(D(int(x))/scale,sum(D(int(y)*int(a))/D(10**6*n) for y,a,n in zip(k,star[i],Ns)))
                          for x,k in zip(W[i,l],K[i,l].T)])
        sw=sum(x for u in table for x,y in u)
        su=sum(min(x,caps) for u in table for x,y in u)
        sd=sum(y for u in table for x,y in u)
        r,=[row for row in curves if (row['T'],int(row['arm']),int(row['step']))==(code,arm,step)]
        for k,x in zip(('W','U','D','Xi','cap'),(sw/1056,su/1056,sd/1056,sw/sd,su/sd)):close(r[k],x)
        checked+=1
        if step==24400 or (code=='04685' and step==10):
            channel='early' if step==10 else ('cold' if code=='04685' else 'warm')
            samples[arm,channel]=(max(B),table,panels)
@lru_cache(None)
def curve(arm,label,value):
    B,table,panels=samples[arm,label]
    def dev(x,y):
        if label=='cold':
            return ((0 if value is None else min(x,caps)/value)-y)/B
        return (value*y-min(x,caps))/caps
    out=D(0)
    for b in rho:
        prod=D(1)
        for pairs,match in zip(table,panels):
            vals=[D(1)+b*dev(x,y) for x,y in pairs]
            assert min(vals)>=0
            prod*=sum(math.prod(vals[j] for j in m) for m in match)/32
        out+=prod/4
    return out
for threshold,batch in primary.items():
    successes=0
    gate=D(threshold)
    for panel in batch["result"]:
        a=panel['arm']
        for c,t in panel['tests'].items():
            if c=='gap':
                for which in ('at0','best','next_test'):
                    v=t.get(which)
                    if not v:continue
                    lo,hi=v['worst_interval']
                    value=curve(a,'warm',D(str(lo)))*curve(a,'cold',None if hi is None else D(str(hi))+D(str(v['delta'])))
                    close(v['lower'],value)
                    assert (value>=gate)==v['certified']
                successes+=int(t['at0']['certified'])
                continue
            y=curve(a,c,D(t['test']))
            close(y,t['score']);successes+=int(y>=gate)
            assert t['passed']==(y>=gate)
            if c=='cold':assert (curve(a,c,D(3))>=gate)==t['above3']
            z=t['interval']
            if z['bound']:
                for k in ('lo','hi'):
                    v=curve(a,c,D(str(z[k])))
                    close(z['e_'+k],v)
                    assert (v>=gate)==((k=='lo')==(c=='cold'))
    assert successes==batch['passed']
assert checked==54
result=dict(non_polynomial_curve_calls=curve.cache_info().misses,comparison_count=len(errors),
            aggregate_rows=checked,precision=getcontext().prec,all_agree=True,comparison_tolerance="2e-13",
            scope="Point ratios, primary scalar e-values and crossings, recorded worst intervals only. No independent optimization of the gap or source-data verification.")
(root/'independent.json').write_text(json.dumps(result,indent=2)+'\n')
print(result)
