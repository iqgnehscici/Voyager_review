"""Compute only structure descriptors. No velocity, displacement or rank is read."""
import hashlib,sys,time,json
from pathlib import Path
import numpy as np
from prepare import digest,atomic,now
from concurrent.futures import ThreadPoolExecutor,as_completed

def extended(x,t,L):
    from graph import cage_features
    root=Path('data/confined');root.mkdir(exist_ok=True)
    h=hashlib.sha256(b'150000:50000:.052:2026')
    h.update(Path('src/cages.cpp').read_bytes())
    for a in [np.asarray(x,float),np.asarray(t,np.int64),np.float64(L)]:
        h.update(np.ascontiguousarray(a).tobytes())
    f=root/(h.hexdigest()+'.npz')
    if not f.exists():
        a=time.perf_counter()
        m,v,acc=cage_features(x,t,L,150000)
        atomic(f,shift=m,var=v,accept=acc,elapsed=time.perf_counter()-a)
    with np.load(f) as buf:
        m,v,acc=(buf[k]for k in ('shift','var','accept'))
    assert np.all(v>0) and np.min(acc)>=0 and np.max(acc)<=1
    return m,v,acc

def prep(key):
    from release import setup
    eta,role,i=key
    d,x,z,L=setup(eta,role,i)
    a=time.perf_counter()
    m,v,ac=extended(x,z,L)
    return d,time.perf_counter()-a,float(np.mean(v)),float(np.mean(ac))

def panel(tag,role,first,stop,workers):
    assert tag in ['HS55','HS58']
    if role=='test':
        assert stop<=json.loads(Path('locks/confirmatory.json').read_text())[tag]['n']
    elif role=='all':
        assert 0<=first<stop<=80
    else:assert role in ('train','val','dev')
    if sys.platform=='win32':
        import psutil
        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    state=int(tag[2:])/100.
    items=[]
    for i in range(first,stop):
        r,id=(('dev',i) if i<12 else ('train',i) if i<64 else ('val',i-64)) if role=='all' else (role,i)
        items.append((state,r,id))
    with ThreadPoolExecutor(workers) as pool:
        futures=[pool.submit(prep,x) for x in items]
        for j,f in enumerate(as_completed(futures)):
            d,sec,v,ac=f.result()
            print(now(),j+1,'of',len(items),d,'elapsed',round(sec,2),'variance',round(v,6),'acceptance',round(ac,6),flush=True)
if __name__=='__main__':
    panel(*sys.argv[1:3],*map(int,sys.argv[3:6]))
