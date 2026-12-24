"""Paired queue and finite-draw comparisons for validation only."""
import numpy as np
from pathlib import Path
from decisions import indexed,table,ci
from pilot import csvout,write_json
import sys
def contrast(left,right,a,b,v,k,alpha=.05):
    x=np.array([[y[k],z[k]]for y,z in zip(right[b,v],left[a,v])])
    est=ci(x,[1,-1],alpha=alpha)
    return dict(arm=b,view=v,component=k,baseline=x[:,1].mean(),second=x[:,0].mean(),delta=est['ratio']-1,
                over_five=bool(abs(est['ratio']-1)>.05),**est)
def queues(tag):
    out=Path('results',tag,'numerics')
    rec,files=indexed(out);assert len(rec)==8
    data=table(rec)
    rows=[contrast(data,data,'MD','alternate',v,c)for v in ('raw','cage','group')for c in ('W','D')]
    csvout(out/'paired-review.csv',rows)
    print(tag,'paired deviation',[(r['view'],r['component'],round(100*r['delta'],3))for r in rows],flush=True)
    largest=max(abs(r['delta']) for r in rows)
    write_json(out/'comparison.json',dict(maximum=largest,further_review=bool(largest>.05)))
def draws(tag):
    root=Path('results',tag)
    rec,files=indexed(root/'val')
    dbl,files2=indexed(root/'val512')
    assert len(rec)==len(dbl)==16
    for r,s in zip(rec,dbl):
        for k in ('role','id','sha'):assert r[k]==s[k]
        assert r['draws']==256 and s['draws']==512
    a,b=table(rec),table(dbl)
    for v in ('raw','cage','group'):
        for key in ['W','D']:
            assert all(p[key]==q[key] for p,q in zip(a['MD',v],b['MD',v]))
    rows=[contrast(a,b,q,q,v,c)for q in ['P','S','L','E2','E4','vector'] for v in ['raw','cage','group']for c in ('W','D')]
    csvout(root/'draw-count.csv',rows)
    print(tag,'256 vs 512, max change by arm',{q:round(max(abs(r['delta']) for r in rows if r['arm']==q),4)for q in ('P','S','L','E2','E4','vector')},flush=True)
if __name__=='__main__':
    for kind in sys.argv[2:]:{'queues':queues,'draws':draws}[kind](sys.argv[1])
