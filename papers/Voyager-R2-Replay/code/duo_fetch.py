"""G10 inputs. Before scoring, verify the complete public archive manifest.
Only the within-species ranks and integer cell identifiers are retained.
"""
import hashlib,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from scipy.spatial import cKDTree
from glass_inputs import entry,raw
from glass_io import check,np
from public_ranks import sha
from duo_names import roster
root=Path('data/duo')
receipt=Path('checks/duo_receipt.json')
def validate_lock():
    if not __debug__:raise RuntimeError("Use Python without -O")
    main=Path('audit/duo_pre.sha256')
    for p in [Path(str(main)+'.sha256'),main]:
        for row in p.read_text().splitlines():
            val,f=row.split('  ',1)
            check(hashlib.sha256(Path(f).read_bytes()).hexdigest()==val)
    check(hashlib.sha256(Path('checks/G10_names.json').read_bytes()).hexdigest() in Path('protocol/53_duo.md').read_text())
    kept=json.loads(Path('checks/G10_names.json').read_text())
    check(roster()==kept and len(kept)==64)
    return kept
def order(x,z):
    y=np.empty((30,len(z)),dtype=np.int16)
    ties=0
    for g in (0,1):
        take=z==g
        p=x[:,take]
        ties+=int(np.count_nonzero(np.diff(np.sort(p,axis=1),axis=1)==0))
        y[:,take]=1+np.argsort(np.argsort(p,axis=1,kind='stable'),axis=1)
        check(np.all(np.sort(y[:,take],axis=1)==np.arange(1,1+take.sum())))
    return y,ties
def path(t,k):return root/f'T{t}_{k}.npz'
def read(t,k):
    with np.load(path(t,k),allow_pickle=False) as h:
        meta=json.loads(str(h['meta']))
        check((meta['T'],meta['id'])==(t,k))
        arr={key:h[key] for key in ('z','xyz','rank','speed')}
        for key,val in arr.items():check(meta['sha_'+key]==sha(val))
    return meta,arr
def get(rec):
    t,k=rec['T'],int(rec['id'])
    addr=entry(t,k)
    check(addr==rec['item'])
    p=path(t,k)
    if p.is_file():return read(t,k)[0]
    a,s=raw(t,k)
    x=np.asarray(a['positions'],float)
    z=np.asarray(a['types'],int)
    L=np.asarray(a['box'],float)
    v=np.asarray(a['trajectory_start_velocities'],float)
    grid=np.asarray(a['time'])
    ix=np.asarray(a['time_indices'],int)
    f=np.asarray(a['is_values'])
    targets=a['trajectory_target_positions']
    check(x.shape==(4096,3) and np.isfinite(x).all() and np.bincount(z).tolist()==[3277,819])
    check(z.shape==(4096,) and L.shape==(3,) and min(L)>0 and max(L)-min(L)<1.e-10)
    check(v.shape==(30,4096,3) and np.isfinite(v).all() and np.isfinite(grid).all())
    check(len(targets)==len(ix)==len(f)==10 and abs(f[-1]-np.exp(-1))<1.e-7)
    check(all(np.shape(y)==v.shape and np.isfinite(y).all() for y in targets))
    check(len(grid)=={'044':169,'056':136}[t] and min(ix)>=0 and max(ix)<len(grid))
    check(np.all(np.diff(grid)>0) and abs(float(a['metadata']['temperature'])-int(t)/100)<1.e-6)
    with np.load(f'data/starts/T{t}_1.npz',allow_pickle=False) as q:
        check(np.array_equal(grid,q['grid']))
    per=x%L
    sep=cKDTree(np.minimum(per,np.nextafter(L,0)),boxsize=L).query(per,k=2)[0][:,1].min()
    check(float(sep)>.60 and np.linalg.norm(L)/64<.60)
    xyz=np.floor(64*per/L).astype(int)
    check(np.all((0<=xyz)&(xyz<64)))
    for m in (1,2,4,8,16,32):
        check(np.array_equal(xyz//(64//m),np.floor(m*per/L).astype(int)))
    d=np.asarray(targets[-1],float)-x[None,:,:]
    disp=d-L*np.rint(d/L)
    rank,tr=order(np.square(disp).sum(axis=2),z)
    speed,tv=order(np.square(v).sum(axis=2),z)
    K=.5*np.square(v).sum(axis=(1,2))
    vals=dict(rank=rank,speed=speed,xyz=xyz.astype(np.uint8),z=z.astype(np.uint8))
    meta=dict(T=t,id=k,name=addr['name'],generation=addr['generation'],size=int(addr['size']),hash=s,
         sha_initial=sha(x),vhash=[sha(y) for y in v],ties=tr,ties_speed=tv,nt=len(grid),grid=sha(grid),
         j=int(ix[-1]),t=float(grid[ix[-1]]),scatter=float(f[-1]),L=float(L[0]),minsep=float(sep),
         comspeed_max=float(np.linalg.norm(v.mean(axis=1),axis=1).max()),ksd=float(K.std()),
         wrapped=int(np.count_nonzero(np.any(np.abs(d)>L/2,axis=2))),
         **{'sha_'+name:sha(arr) for name,arr in vals.items()})
    with p.with_suffix('.part').open('wb') as stream:
        np.savez_compressed(stream,meta=json.dumps(meta,sort_keys=True),**vals)
    p.with_suffix('.part').replace(p)
    return read(t,k)[0]
def validate(rows,kept):
    check([(x['T'],x['id'],x['generation'],x['name'],x['size']) for x in rows]==
          [(y['T'],y['id'],y['item']['generation'],y['item']['name'],int(y['item']['size'])) for y in kept])
    g1=json.loads(Path('results/KA/inputs_G1.json').read_text())
    old=sum([json.loads(Path('checks/'+name+'_receipt.json').read_text()) for name in ['reserved','address']],[])
    check(len(old)==80+48 and len(g1)==160)
    for a,pri in [('hash',{y['sha256'] for y in g1}),('sha_initial',set())]:
        check(len({y[a] for y in rows})==64 and not {y[a] for y in rows}&(pri|{y[a] for y in old}))
    vs={v for x in rows for v in x['vhash']}
    check(len(vs)==30*64 and not vs&({v for x in g1 for v in x['hash_v']}|{v for x in old for v in x['vhash']}))
    for x in rows:
        check(x['minsep']>.60 and x['nt']=={'044':169,'056':136}[x['T']])
    if receipt.exists():
        check(rows==json.loads(receipt.read_text()))
def run():
    kept=validate_lock()
    root.mkdir(parents=True,exist_ok=True)
    rows=[]
    with ThreadPoolExecutor(2) as pool:
        for i,r in enumerate(pool.map(get,kept),1):
            print(i,r['name'],r['hash'][:14],flush=True)
            rows.append(r)
    validate(rows,kept)
    if not receipt.exists():receipt.write_text(json.dumps(rows,indent=2,sort_keys=True)+'\n')
    print('verified',len(rows),sum(x['size'] for x in rows),len(rows)*30)
if __name__=='__main__':run()

