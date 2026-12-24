"""Pinned public objects only. Stream raw files and retain starting configurations for G2."""
import json,sys,hashlib,subprocess,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from glass_io import TEMPS,entry,checked,check,np
public="https://storage.googleapis.com/deepmind-research-glassy-dynamics/"
def cases(T,group):
    if group==0:return [1,2,3]
    if group==1:
        rng=np.random.default_rng([620425,int(T)])
        return [int(10001+10*i+rng.integers(10)) for i in range(40)]
    return list(range(1,400 if T in ('050','056') else 100 if T=='04685' else 1,25))
def raw(T,k):
    e=entry(T,k)
    check(e['name']==f'public_dataset/temperature_{T}/'+('train' if k<10000 else 'test')+f'/aggregated_data_{k}.pickle')
    p=Path(f'data/KAmeta/T{T}_{k}.bin')
    if p.exists():data=p.read_bytes()
    else:
        for wait in [0,2,10,20]:
            if wait:time.sleep(wait)
            try:
                url=public+e['name']+(('?generation='+e['generation']) if wait else '')
                data=subprocess.check_output(['curl','-fsS','--max-time','180','--retry','2','--max-filesize','40500000',url])
                checked(data,e);break
            except (subprocess.CalledProcessError,ValueError):
                print("retry",T,k,wait,flush=True)
        else:raise IOError(e['name'])
    return checked(data,e),hashlib.sha256(data).hexdigest()
def prep(case):
    T,k=case
    a,digest=raw(T,k)
    dest=Path('data/starts')/f'T{T}_{k}.npz'
    assert a['positions'].shape==(4096,3) and a['types'].shape==(4096,) and np.allclose(a['box'],a['box'][0])
    np.savez_compressed(dest,x=a['positions'],types=a['types'],box=a['box'],grid=a['time'],T=a['metadata']['temperature'],ID=k,source=digest)
    print('start',T,k,digest[:12],flush=True)
def run():
    d=Path('data/starts');d.mkdir(parents=True,exist_ok=True)
    locks=[dict(T=t,id=k,group=g,**entry(t,k)) for g in [0,1,2] for t in TEMPS for k in cases(t,g)]
    s=Path('checks/KA_locked_inputs.json')
    payload=json.dumps(locks,indent=1)+'\n'
    if s.exists():check(s.read_text()==payload)
    else:s.write_text(payload)
    jobs=[(T,i) for T in ['050','056','04685','044'] for i in cases(T,2) or [1] if not (d/f'T{T}_{i}.npz').exists()]
    with ThreadPoolExecutor(3) as pool:list(pool.map(prep,jobs))
if __name__=="__main__":run()

