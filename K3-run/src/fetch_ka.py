"""Rehydrate only named KA test endpoints (G8/G10) or starts only (G6).
Run inside K3-run. No pickle deserialization. Validate pinned bytes and reductions."""
import hashlib,json,sys,subprocess,time,os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import numpy as np
sys.path.insert(0,'data/replay/code')
from glass_io import checked
BASE='https://storage.googleapis.com/deepmind-research-glassy-dynamics/'
def digest(a): return hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()
def manifest():
    for group,listing,rcv in [('G6','KA_G6starts','rank_geometry'),('G8','G8_names','reserved_receipt'),('G10','G10_names','duo_receipt')]:
        read=lambda key:json.loads(Path('data/replay/checks/'+key+'.json').read_text())
        refs={(r['T'],int(r['id'])):r for r in read(rcv)}
        for q in read(listing):
            t,i=q['T'],int(q['id'])
            e=q.get('item',q)
            assert e['name']==f"public_dataset/temperature_{t}/"+('train' if i<10000 else 'test')+f"/aggregated_data_{i}.pickle"
            yield group,t,i,e,refs[t,i]
def acquire(job):
    group,t,i,e,ref=job
    d=Path(f'data/{group}/T{t}_{i}.npz')
    d.parent.mkdir(parents=True,exist_ok=True)
    expected=ref['source_sha256' if group=='G6' else 'hash']
    if d.exists():
        with np.load(d,allow_pickle=False) as a:
            assert str(a['sha'])==expected
        return d
    for k in range(4):
        url=BASE+e['name']+('?generation='+e['generation'] if k%2 else '')
        try:
            data=subprocess.check_output(['curl.exe','-fsSL','--max-time','240','--max-filesize','40000000',url])
            assert hashlib.sha256(data).hexdigest()==expected
            a=checked(data,e)
            break
        except (subprocess.CalledProcessError,AssertionError,ValueError) as exc:
            print('failed attempt',d,k,exc,flush=True)
            if k==3: raise
            time.sleep([3,8,18][k])
    x=np.array(a['positions'],float)
    z=np.array(a['types'],int)
    L=np.array(a['box'],float)
    assert x.shape==(4096,3) and np.bincount(z).tolist()==[3277,819] and np.ptp(L)<1.e-10
    T=float(a['metadata']['temperature'])
    assert abs(T-float('0.'+t[1:]))<1.e-8
    kwargs=dict(x=x,types=z,box=L,T=T,ID=i,sha=expected)
    if group!='G6':
        assert digest(x)==ref['sha_initial']
        assert [digest(v) for v in np.array(a['trajectory_start_velocities'],float)]==ref['vhash']
        u=np.array(a['trajectory_target_positions'][-1],float)-x[None]
        assert u.shape==(30,4096,3) and np.isfinite(u).all()
        u-=L*np.rint(u/L)
        rank=np.empty((30,4096),np.int16)
        for ty in (0,1):
            y=np.square(u[:,z==ty]).sum(axis=2)
            rank[:,z==ty]=np.argsort(np.argsort(y,axis=1,kind='stable'),axis=1)+1
        assert digest(rank)==ref['sha_rank']
        j=int(a['time_indices'][-1])
        assert j==ref['j'] and float(a['time'][j])==ref['t']
        kwargs.update(u=u,lag=ref['t'],index=j)
    with d.with_suffix('.tmp').open('wb') as fh:
        np.savez(fh,**kwargs)
    d.with_suffix('.tmp').replace(d)
    return d
if __name__=='__main__':
    tasks=list(manifest())
    assert len(tasks)==176 and len(set(r[3]['name'] for r in tasks))==176
    if sys.argv[1:]:tasks=[r for r in tasks if r[0] in sys.argv[1:]]
    tasks.sort(key=lambda r:(r[0]!='G6',r[2],r[1]))
    start=time.time()
    with ThreadPoolExecutor(4) as pool:
        futures=[pool.submit(acquire,r) for r in tasks]
        nfail=0
        for j,f in enumerate(as_completed(futures),1):
            if f.exception():
                nfail+=1
                print('FAIL',repr(f.exception()),flush=True)
            else:print(j,len(tasks),f.result(),round(time.time()-start,2),flush=True)
            if nfail>=6:
                for other in futures: other.cancel()
                break
        assert nfail==0
