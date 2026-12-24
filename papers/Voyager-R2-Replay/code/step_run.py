"""G7 matched clocks: two integrations for each new velocity. No test statistics."""
from glass_md import start,evolve,steps,nend
from rank_fetch import ids,states
from rank_run import check_start
from rank_export import ranks
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import hashlib,json,sys,time
import numpy as np
from scipy.spatial import cKDTree
root=Path("data/step")
def jobs():
    return [(t,k,b) for b in range(12) for k in ids for t in states]
def where(job):
    return root/"{}_id{:03}_r{:02}.npz".format(*job)
def seed(job):
    t,k,b=job
    x,i,L,theta=start(t,k)
    rng=np.random.default_rng([621421,int(t),k,b])
    v=rng.standard_normal(x.shape);v-=v.mean(axis=0);v*=np.sqrt((v.size-3)*theta/np.sum(v*v))
    return x,v,i,L
def neighbor(d,x,i,L):
    pair=cKDTree(x%L,boxsize=L).query_pairs(1.64*L/16,output_type='ndarray')
    uv=np.vstack((pair,pair[:,::-1]))
    a,b=uv[np.lexsort((uv[:,1],uv[:,0]))].T
    assert (a!=b).all() and np.all(np.bincount(a,minlength=len(i))>0)
    sums=np.zeros_like(d);np.add.at(sums,a,d[b])
    return ranks(d-sums/np.bincount(a,minlength=len(i))[:,None],i)
def launch(job,only_verify=False):
    x,v,i,L=seed(job)
    p=where(job)
    t,k,b=job
    vh=hashlib.sha256(v.tobytes()).hexdigest()
    if not p.exists() and not only_verify:
        prev=None
        r=[];rel=[];energy=[];over=[];msd=[];hashes=[]
        for fd in [1,2]:
            X,s,_=evolve(x,v,i,L,.003/fd,np.array(steps)*fd)
            assert hashlib.sha256(v.tobytes()).hexdigest()==vh
            hashes.append(hashlib.sha256(X.tobytes()).hexdigest())
            if prev is not None:
                gap=X-prev;gap-=L*np.rint(gap/L)
                path=(gap*gap).sum(axis=-1).mean(axis=1)
            prev=X
            d=X-x;d-=L*np.rint(d/L)
            sq=(d*d).sum(axis=-1)
            r.append([ranks(h,i) for h in d])
            rel.append(neighbor(d[steps.index(nend[t])],x,i,L))
            energy.append(s)
            msd.append(sq.mean(axis=1));over.append((sq<.09).mean(axis=1))
        tmp=p.with_suffix(".part")
        with tmp.open("wb") as f:
            np.savez_compressed(f,vh=vh,positions_sha256=hashes,steps=steps,rank=r,relative=rel,
                                energy=energy,overlap=over,msd=msd,path=path)
        tmp.rename(p)
    with np.load(p,allow_pickle=False) as a:
        assert str(a["vh"])==vh and a["steps"].tolist()==steps
        assert a["rank"].shape==(2,13,4096) and a["relative"].shape==(2,4096)
        for s,n in [(0,3277),(1,819)]:
            for key in ("rank","relative"):
                assert (np.sort(a[key][...,i==s],axis=-1)==np.arange(1,n+1)).all()
        for key in ("path","msd","overlap","energy"):
            assert np.isfinite(a[key]).all()
        assert a['energy'].shape==(2,13,6)
        en=a["energy"]
        return dict(state=t,id=k,b=b,vh=vh,drift=en[:,:,3].max(axis=1).tolist(),
                    com=en[:,:,4].max(axis=1).tolist(),sha256=hashlib.sha256(p.read_bytes()).hexdigest())
def main(w):
    root.mkdir(exist_ok=True,parents=True)
    geo=[check_start(t,k) for t in states for k in ids]
    assert geo==json.loads(Path("checks/rank_geometry.json").read_text())
    previous={r["vh"] for r in json.loads(Path("audit/rank_outputs.json").read_text())}
    js=jobs()
    assert len(js)==len(set(js))==384
    print("Paired jobs",len(js),"workers",w,"max force error",max(r['force_rms'] or 0 for r in geo))
    starttime=time.monotonic();rows=[]
    with ProcessPoolExecutor(w) as pool:
        for j,a in enumerate(pool.map(launch,js)):
            rows.append(a)
            if j%4==0 or j==len(js)-1:
                print("paired",j+1,"in %.1f s"%(time.monotonic()-starttime),
                      "max energy",max(max(r["drift"]) for r in rows),"COM",max(max(r["com"]) for r in rows),flush=True)
    assert len(set(r["vh"] for r in rows)-previous)==384
    Path('audit/step_outputs.json').write_text(json.dumps(rows,indent=1)+'\n')
    assert max(max(r['com']) for r in rows)<1.e-6 and max(max(r['drift']) for r in rows)<.002
    print('G7 paired integration checks passed')
if __name__=="__main__":main(int(sys.argv[1]) if len(sys.argv)>1 else 2)

