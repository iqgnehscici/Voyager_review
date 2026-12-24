"""T48 development and G8 reserved downloader. Retain rank reductions only.
Run inside R2. No pickle.load and no external code or shell interpolation.
"""
from glass_inputs import entry,raw
from glass_io import check,np
import json,sys,hashlib,os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from scipy.spatial import cKDTree
root=Path('data/public_ranks')
def sha(a):return hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()
def previous():
    g=json.loads(Path('results/KA/inputs_G1.json').read_text())
    assert len(g)==160
    return g
def groups(arm):
    old={(x['T'],x['ID']):x for x in previous()}
    if arm=='pilot':
        return [(t,k) for t in ['044','056'] for k in sorted(j for u,j in old if u==t)[::5]]
    assert arm=='reserved'
    p=Path('protocol/49_holdout.md')
    assert p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==Path(str(p)+'.sha256').read_text().split()[0]
    ref=Path('checks/G8_names.json')
    assert hashlib.sha256(ref.read_bytes()).hexdigest() in p.read_text()
    lst=json.loads(ref.read_text())
    pairs=[]
    for rec in lst:
        t,k=rec["T"],rec["id"]
        assert (t,k) not in old and k>=10000 and entry(t,k)==rec['item']
        pairs.append((t,k))
    assert len(pairs)==len(set(pairs))
    return pairs
def one(t,k):
    p=root/f'T{t}_{k}.npz'
    if p.exists():
        with np.load(p,allow_pickle=False) as f:
            assert (str(f['T']),int(f['id']))==(t,k)
            r=json.loads(str(f['meta']))
            assert r['sha_rank']==sha(f['rank'])
            return r
    a,s=raw(t,k)
    g=entry(t,k)
    x=np.asarray(a['positions'],float)
    L=np.asarray(a['box'],float)
    z=np.asarray(a['types'],int)
    v=np.asarray(a['trajectory_start_velocities'],float)
    grid=np.asarray(a['time'])
    ix=np.asarray(a['time_indices'],int)
    val=np.asarray(a['is_values'])
    check(L.shape==(3,) and max(L)-min(L)<1.e-10 and min(L)>0)
    check(x.shape==(4096,3) and np.isfinite(x).all())
    check(z.shape==(4096,) and np.bincount(z).tolist()==[3277,819])
    check(abs(float(a['metadata']['temperature'])-float('0.'+t[1:]))<1.e-6)
    check(v.shape==(30,4096,3) and np.isfinite(v).all())
    vdig=[sha(y) for y in v]
    check(len(set(vdig))==30)
    check(len(ix)==len(val)==len(a['trajectory_target_positions'])==10 and abs(val[-1]-np.exp(-1))<1.e-7)
    check(np.all(np.diff(grid)>0) and min(ix)>=0 and max(ix)<len(grid))
    with np.load(f'data/starts/T{t}_1.npz',allow_pickle=False) as u:
        check(np.array_equal(u['grid'],grid))
    block=np.asarray(a['trajectory_target_positions'][-1],float)
    check(block.shape==v.shape and np.isfinite(block).all())
    periodic=x%L
    check(cKDTree(np.minimum(periodic,np.nextafter(L,0)),boxsize=L).query(periodic,k=2)[0][:,1].min()>.60)
    cells=np.ravel_multi_index(np.floor(4*periodic/L).astype(int).T,(4,4,4)).astype(np.uint8)
    delta=block-x[None,:,:]
    d=delta-L*np.rint(delta/L)
    sq=(d*d).sum(axis=-1)
    rank=np.empty((30,len(x)),np.int16);ties=0
    for ty in (0,1):
        inpart=z==ty
        m=sq[:,inpart]
        ties+=int(np.count_nonzero(np.diff(np.sort(m,axis=1),axis=1)==0))
        rank[:,inpart]=np.argsort(np.argsort(m,axis=1,kind='stable'),axis=1)+1
    K=.5*np.square(v).sum((1,2))
    meta=dict(T=t,id=k,name=g['name'],generation=g['generation'],size=int(g['size']),hash=s,sha_rank=sha(rank),
        sha_initial=sha(x),vhash=vdig,grid=sha(grid),nt=len(grid),j=int(ix[-1]),t=float(grid[ix[-1]]),scatter=float(val[-1]),
        ties=ties,comspeed_max=float(np.linalg.norm(v.mean(1),axis=1).max()),ksd=float(K.std()),
        wrapped=int(np.count_nonzero(np.any(np.abs(delta)>L/2,axis=2))))
    with p.with_suffix('.part').open('wb') as h:
        np.savez_compressed(h,meta=json.dumps(meta,sort_keys=True),id=k,T=t,species=z.astype(np.uint8),cells=cells,rank=rank)
    p.with_suffix('.part').replace(p)
    return meta
def run(arm):
    jobs=groups(arm);root.mkdir(parents=True,exist_ok=True)
    print(arm,len(jobs),flush=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        ans=[]
        for i,r in enumerate(pool.map(lambda args:one(*args),jobs),1):
            print(i,r['name'],r['hash'][:14],flush=True)
            ans.append(r)
    v=[w for r in ans for w in r['vhash']]
    check(len(set(v))==len(v)==30*len(jobs))
    check(len(set(r['sha_initial'] for r in ans))==len(jobs))
    if arm=='reserved':
        prior={w for r in previous() for w in r["hash_v"]}
        check(not set(v)&prior)
        h={r['sha256'] for r in previous()}
        check(not set(r['hash'] for r in ans)&h)
    else:
        old={(r["T"],r["ID"]):r['sha256'] for r in previous()}
        check(all(old[(r['T'],r['id'])]==r['hash'] for r in ans))
    Path(f'checks/{arm}_receipt.json').write_text(json.dumps(ans,indent=2)+'\n')
    print('verified',len(ans),len(v),flush=True)
if __name__=='__main__':run(sys.argv[1])

