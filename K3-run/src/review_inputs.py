"""Compact evidence for the five primary tests. Does not replace trajectory-level reproduction."""
from pathlib import Path
import numpy as np
import sys,json
from decisions import indexed,table
from prepare import digest,asjson,now

def extract(tag,role='test'):
    assert tag in ['HS55','HS58'] and role in ['test','pilot','val']
    d=Path('results',tag,role)
    rec,files=indexed(d)
    by=table(rec)
    if role=='test':
        assert (d/'receipt.json').exists()
    out=Path('results','review',tag+'-'+role)
    out.mkdir(parents=True,exist_ok=True)
    arrays={}
    l=None
    for name in ('raw','group'):
        for key in ('W','D','Q'):
            a=[]
            for p in files:
                with np.load(p) as f:a.append(f['MD_'+name+'_'+key])
            arrays[name+'_'+key]=np.stack(a)
        for key in ('a1','M','B_D'):
            arrays[name+'_'+key]=np.array([r[key]for r in by['MD',name]])
        size=arrays[name+'_W'].shape[1]
        l=int((1+np.sqrt(1+8*size))/2)
        assert size==l*(l-1)//2
    for (arm,view),rows in by.items():
        for q in ('W','D'):arrays[f'mean_{arm}_{view}_{q}']=np.array([r[q] for r in rows],float)
    arrays['ids']=np.array([r['id']for r in rec])
    arrays['ell']=np.array(l,dtype=np.int64)
    np.savez_compressed(out/'measurements.npz',**arrays)
    names=['limits.json','summary.csv','intervals.csv','by-start.csv']
    if role!='pilot':names.extend(['decision.json','screens.json','marginals.csv','spectra.csv'])
    for f in names:
        (out/f).write_bytes((d/f).read_bytes())
    man={name:digest(out/name)for name in [*names,'measurements.npz']}
    asjson(out/'source.json',dict(dataset=tag,role=role,starts=len(rec),ell=l,utc=now(),
        alpha=.05 if role=='pilot' else .01,files=man,parents={p.name:digest(p)for p in files}))
    print('prepared review input',tag,role,len(rec),l)
if __name__=='__main__':extract(*sys.argv[1:])
