"""G6 numerical generation. Save endpoint displacements, no scoring here."""
from glass_md import start,evolve,direct,nend,steps
from rank_fetch import ids,states
from scipy.spatial import cKDTree
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import hashlib,json,sys,time
import numpy as np
root=Path("data/ranks")
def setup(t,k,b):
    x,i,L,theta=start(t,k)
    assert abs(theta-float("0."+t[1:]))<1.e-9
    rng=np.random.default_rng([621211,int(t),k,b])
    v=rng.standard_normal(x.shape);v-=v.mean(axis=0);v*=np.sqrt((v.size-3)*theta/np.sum(v*v))
    return x,v,i,L
def alljobs():
    for b in range(24):
        for k in ids:
            for t in states:
                yield (t,k,b,1)
                if k in ids[:2] and b<8:yield (t,k,b,2)
def where(job):
    return root/"{}_id{:03}_r{:02}_d{}.npz".format(*job)
def check_start(t,k):
    x,v,i,L=setup(t,k,0)
    assert x.shape==(4096,3) and np.isfinite(x).all()
    assert np.bincount(i).tolist()==[3277,819]
    tree=cKDTree(x%L,boxsize=L)
    d=tree.query(x%L,k=2)[0][:,1].min()
    assert d>.6
    ind=tree.query_pairs(1.64*L/16,output_type='ndarray').flatten()
    degree=np.bincount(ind,minlength=4096)
    assert min(degree)>0
    rel=None
    if k==ids[0]:
        f,_=direct(x,i,L)
        f2=evolve(x,v,i,L,.003,[0])[-1]
        rel=np.linalg.norm(f2-f)/np.linalg.norm(f)
        assert rel<1.e-9
    with np.load(f'data/starts/T{t}_{k}.npz',allow_pickle=False) as z: digest=str(z['source'])
    return dict(T=t,id=k,minsep=d,side=L,min_neighbors=int(min(degree)),force_rms=rel,source_sha256=digest)
def single(job):
    t,k,b,factor=job
    p=where(job)
    x,v,i,L=setup(t,k,b)
    vh=hashlib.sha256(v.tobytes()).hexdigest()
    if not p.exists():
        grid=np.array([z for z in steps if z<=nend[t]])
        X,rows,_=evolve(x,v,i,L,.003/factor,grid*factor)
        d=X[-1]-x;d-=L*np.rint(d/L)
        tmp=p.with_suffix(".part")
        with tmp.open('wb') as fw:
            np.savez(fw,disp=d,stats=rows,vh=vh,steps=grid*factor)
        tmp.rename(p)
    with np.load(p,allow_pickle=False) as z:
        assert str(z["vh"])==vh and z["steps"][-1]==nend[t]*factor and z["disp"].shape==(4096,3)
        assert np.isfinite(z['disp']).all()
        a=z["stats"][-1]
    return dict(state=t,id=k,b=b,factor=factor,vh=vh,drift=a[3],com=a[4],sha256=hashlib.sha256(p.read_bytes()).hexdigest())
def main(w):
    root.mkdir(exist_ok=True,parents=True)
    valid=[check_start(t,k) for t in states for k in ids]
    assert len({r['source_sha256'] for r in valid})==32
    Path('checks/rank_geometry.json').write_text(json.dumps(valid,indent=1)+'\n')
    jobs=list(alljobs())
    assert len(jobs)==len(set(jobs))==800
    print('Jobs',len(jobs),'workers',w,'max RMS',max(r["force_rms"] or 0 for r in valid))
    rows=[];a=time.monotonic()
    with ProcessPoolExecutor(w) as pool:
        for j,r in enumerate(pool.map(single,jobs)):
            rows.append(r)
            if j%8==0 or j==799:
                print('completed',len(rows),'in %.1fs'%(time.monotonic()-a),'energy',max(r['drift'] for r in rows),'COM',max(r['com'] for r in rows),flush=True)
    Path('audit/rank_outputs.json').write_text(json.dumps(rows,indent=1)+'\n')
    assert len(set(r['vh'] for r in rows))==768
    assert max(r['com'] for r in rows)<1e-6 and max(r['drift'] for r in rows)<.002
    print('G6 simulation checks passed')
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 2)

