"""Exact integer certificate for the two C6 curves. No raw positions needed.
The .npz counts are also obtained independently from the home destinations by
verify_evidence.py. All products here use Python integers. Decimal outputs only
display their ratios. No hypothesis is refit and no d is selected.
"""
from pathlib import Path
from fractions import Fraction
import numpy as np
import math, json, csv
from decimal import Decimal,localcontext
from functools import lru_cache
K=4096
base=Path('results/depth')
def fmt(a,b):
    with localcontext() as ctx:
        ctx.prec=23
        return str(Decimal(a)/Decimal(b))
def read(g):
    with np.load(base/f'G{g}_stat.npz',allow_pickle=False) as z:
        ids=z['ids']; raw=z['obs'][:,0]*K
    assert raw.shape==(16,3,2,32,12) and np.isfinite(raw).all()
    assert (ids==np.arange(16)*25+(1 if g==2 else 13)).all()
    assert np.array_equal(raw,np.rint(raw)) and raw.min()>=0
    assert raw[:,:,1].max()<=K and raw[:,:,0].max()<=K**2
    assert np.array_equal(raw[:,:,1],np.broadcast_to(raw[:,:1,1],(16,3,32,12)))
    return raw.astype(np.int64).tolist()
def ecount(data,a,b):
    """u = a/b and lambda in {5,10,18,20}/20."""
    den=20*a*K
    total=0
    for d in range(3):
        for r in [5,10,18,20]:
            prod=1
            for block in data:
                D,S=block[d]
                mat=0
                for x,y in zip(D,S):
                    mat+=math.prod(den+r*(b*v-a*w) for v,w in zip(x,y))
                prod*=mat
            total+=prod
    return total,(den**12*32)**16*12
def compute(g):
    with (base/f'G{g}_limits.csv').open() as f:
        h=[r for r in csv.DictReader(f) if r['kind']=='full']
    data=read(g)
    @lru_cache(None)
    def val(a,b):
        assert a>=b>0
        return ecount(data,a,b)
    res={}
    n,d=val(1,1);res['e1']=fmt(n,d)
    for t in [80,380,560]:
        # Last target is for a separate union of the 19 and nine scale checks.
        # It is a sensitivity report, not a choice between targets.
        lo=Fraction(1);hi=Fraction(2)
        for step in range(31):
            m=(lo+hi)/2
            n,d=val(m.numerator,m.denominator)
            if n>=t*d:lo=m
            else:hi=m
        b=10**6
        a=int(lo*b)
        n,d=val(a,b);u,v=val(a+1,b)
        assert n>=t*d and u<t*v
        if t!=560:
            prior=next(float(r['lower']) for r in h if int(r['target'])==t)
            assert a/b-2.e-7<=prior<=(a+1)/b
        res[str(t)]=dict(low_num=a,denom=b,e_lo=fmt(n,d),e_hi=fmt(u,v),
                         residual_share_low=fmt(a-b,a),
                         above_margin_bits=(n-t*d).bit_length(),below_margin_bits=(t*v-u).bit_length())
    return res
def sharp():
    rows=[]
    for a in [Fraction(7,6),Fraction(5,2)]:
        for l in [2,5,20,100,1000,1000000]:
            n=l*l;p=a/n;q=Fraction(1,l)
            # Independent state summation checks the formulas for the binary example.
            states=[(0,0,p*(1-q)),(0,n,p*q),(n,l,1-p)]
            d=sum(x[2]*y[2]*min((x[0]-y[0])**2,(x[1]-y[1])**2)
                  for x in states for y in states if (x[0]-y[0])*(x[1]-y[1])<0)
            I=n*(p*(1-p)+q*(1-q));H=n*q*(1-q);V=p*n*n*q*(1-q)
            assert (V-H)/V==1-1/a and d/(2*V)==(1-p)*(1-q)
            rows.append(dict(target=str(a),n=n,delta=float(d/(2*I)),share=float((V-H)/V),ratio=float(d/(2*V))))
    return rows
if __name__=='__main__':
    r={str(g):compute(g) for g in [2,4]}
    print(json.dumps(r,indent=1))
    r['sharpness']=sharp()
    Path('checks/pooled_exact.json').write_text(json.dumps(r,indent=1)+'\n')
