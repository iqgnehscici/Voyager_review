"""Reduce G1 and G2 to ordered home hits. No output or choices based on scientific statistics.
G1 source objects are streamed, checked and discarded. Keep the manifest.
"""
import hashlib,time,json,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.spatial import cKDTree
from glass_io import TEMPS,check
from glass_inputs import cases,raw
obs=Path("data/hits");obs.mkdir(exist_ok=True,parents=True)
flags=Path("results/KA");flags.mkdir(exist_ok=True,parents=True)
def filename(group,T,k):
    return obs/f'G{group}_T{T}_{k}.npz'
def disp(x,L):
    return x-L*np.rint(x/L)
def sample_grid(T):
    with np.load(f'data/starts/T{T}_1.npz',allow_pickle=False) as a:
        return a['grid'].copy()
def reduce(a,source,T,k,group):
    x=np.ascontiguousarray(a['positions'],float)
    ty=np.asarray(a['types'],np.int8)
    box=np.asarray(a['box'],float).reshape(-1)
    check(box.shape==(3,) and max(box)-min(box)<1e-10)
    L=box[0]
    x0=np.remainder(x,L)
    tree=cKDTree(np.minimum(x0,np.nextafter(L,0.)),boxsize=L)
    sep=tree.query(x0,k=2)[0][:,1].min()
    check(x.shape==(4096,3) and ty.shape==(4096,) and set(np.unique(ty))=={0,1})
    vel=np.asarray(a['trajectory_start_velocities'],float)
    check(vel.shape==(30 if group==1 else 24 if group==2 else 8,len(ty),3))
    K=.5*np.square(vel).sum(axis=(1,2))
    vcom=np.linalg.norm(vel.mean(1),axis=1)
    vhash=[hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for v in vel]
    check(len(set(vhash))==len(vel))
    grid=np.asarray(a['time'])
    idx=np.asarray(a['time_indices'],int)
    if group==1: check(len(idx)==10 and abs(a['is_values'][-1]-np.exp(-1))<1.e-7)
    check(np.all((idx>=0)&(idx<len(grid))) and np.all(np.diff(grid)>0))
    fixed=(group!=1 or np.array_equal(grid,sample_grid(T)))
    check(sep>.60)
    info=dict(group=group,T=T,ID=k,sha256=source,n=len(ty),minsep=float(sep),nrep=len(vel),box=L,ksd=float(K.std()),
            vcom_max=float(vcom.max()),hash_v=vhash,exact_grid=bool(fixed),selected=int(idx[-1]),n_grid=len(grid))
    arrays=dict(x=x,ty=ty,L=L,group=group,id=k,T=T,grid=grid,times=grid[idx],indices=idx,K=K)
    allhits=[];tails=[];coms=[]
    for z,blk in enumerate(a['trajectory_target_positions']):
        X=np.asarray(blk,dtype=float)
        check(X.shape==vel.shape and np.isfinite(X).all())
        d=np.remainder(X,L)
        gap,home=tree.query(d,distance_upper_bound=.35000000001)
        def at(r):
            return np.where(gap<=r,home,-1).astype(np.int16)
        allhits.append(at(.3))
        vec=X-x[None,:,:]
        drift=vec.mean(1)
        coms.append(np.linalg.norm(drift,axis=1))
        if z==len(idx)-1:
            arrays['small']=at(.25)
            if sep>.70:arrays['large']=at(.35)
            dx,ix=tree.query((X-drift[:,None,:])%L,distance_upper_bound=.30000000001)
            arrays['centered']=np.where(dx<=.3,ix,-1).astype(np.int16)
        move=np.linalg.norm(disp(vec,L),axis=2)
        tail=[]
        for cut in [np.ones(len(ty),bool),ty==0]:
            M=move[:,cut]
            tail.append([np.mean(M>=r-.30,axis=1) for r in [1.,2.,4.,6.]]+[np.mean(M*M,axis=1)])
        tails.append(tail)
    check(len(allhits)==len(idx))
    path=filename(group,T,k)
    with path.with_suffix('.part').open('wb') as f:
        np.savez_compressed(f,**arrays,hits=allhits,tail=tails,com=coms)
    path.with_suffix('.part').replace(path)
    info['reduction_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
    path.with_suffix('.json').write_text(json.dumps(info,sort_keys=True)+'\n')
    return info
def get_G1(job):
    T,k=job
    f=filename(1,T,k)
    if f.is_file() and f.with_suffix('.json').is_file():
        item=json.loads(f.with_suffix('.json').read_text())
        check(item['reduction_sha256']==hashlib.sha256(f.read_bytes()).hexdigest())
        return item
    a,dig=raw(T,k)
    check(a['metadata']['temperature']==float('0.'+T[1:]))
    return reduce(a,dig,T,k,1)
def get_G2(T,k,g):
    from glass_md import path,newvel
    x,_,ty,L=newvel(T,k,0)
    vs=[];xs=[];q=hashlib.sha256()
    for b in range(24 if g==2 else 8):
        f=path((T,k,b,g-1))
        q.update(hashlib.sha256(f.read_bytes()).digest())
        with np.load(f,allow_pickle=False) as a:
            if b:check(np.array_equal(grid,a['step']*.003))
            grid=a['step']*.003
            xs.append(a['X'].copy());v=newvel(T,k,b)[1]
            check(hashlib.sha256(v.tobytes()).hexdigest()==a['vhash'])
            vs.append(v)
    return reduce(dict(positions=x,types=ty,box=[L]*3,time=grid,time_indices=np.arange(len(grid)),trajectory_start_velocities=vs,trajectory_target_positions=np.stack(xs,axis=1)),q.hexdigest(),T,k,g)
def summarize(items,tag):
    hset=[h for r in items for h in r["hash_v"]]
    path=flags/f'inputs_{tag}.json'
    path.write_text(json.dumps(items,sort_keys=True,indent=1)+'\n')
    print(tag,'rows',len(items),'unique velocities',len(set(hset)),'same grid',sum(x['exact_grid'] for x in items),
          'minimum initial distance',min(x['minsep'] for x in items),'maximum std(K0)',max(x['ksd'] for x in items),flush=True)
    check(len(hset)==len(set(hset)))
if __name__=='__main__':
    if sys.argv[1]=='G1':
        jobs=[(t,k) for t in TEMPS for k in cases(t,1)]
        start=time.monotonic();items=[]
        with ThreadPoolExecutor(int(sys.argv[2])) as p:
            for item in p.map(get_G1,jobs):
                items.append(item)
                if len(items)%5==0:print('cached public endpoint summaries',len(items),len(jobs),round(time.monotonic()-start,1),flush=True)
        summarize(items,'G1')
    else:
        for T in sys.argv[2:]:
            g=int(sys.argv[1])
            summarize([get_G2(T,k,g) for k in (cases(T,2) if g==2 else [1,26])],f'G{g}_{T}')

