"""G6. Validate complete sealed integration then reduce to within-species ranks and fixed cells."""
from pathlib import Path
import hashlib,json
import numpy as np
from scipy.spatial import cKDTree
K=4096
def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def verify():
    from rank_run import where,alljobs,ids,states
    for manifest in ('audit/rank_pre.sha256','audit/rank_scoring_pre.sha256'):
        for ln in Path(manifest).read_text().splitlines():
            h,f=ln.split(maxsplit=1)
            assert sha(f)==h,f
    rows=json.loads(Path("audit/rank_outputs.json").read_text())
    geo=json.loads(Path("checks/rank_geometry.json").read_text())
    assert len(rows)==800 and len(set(r['vh'] for r in rows))==768
    assert len(geo)==32 and len(set(r['source_sha256'] for r in geo))==32
    for r,j in zip(rows,alljobs(),strict=True):
        assert (r['state'],r['id'],r['b'],r['factor'])==j
        assert r['drift']<.002 and r['com']<1.e-6 and sha(where(j))==r['sha256'],j
    for t in states:
        for k in ids:
            g=next(g for g in geo if g['T']==t and g['id']==k)
            assert g['minsep']>.60 and g['min_neighbors']>=1
            if k==ids[0]:assert g['force_rms']<1.e-9
            with np.load(f'data/starts/T{t}_{k}.npz',allow_pickle=False) as a:
                assert g['source_sha256']==str(a['source']) and g['side']==float(a['box'][0])
    print('G6 manifest, geometry and stability checks passed',max(r['drift'] for r in rows),max(r['com'] for r in rows))
def ranks(d,typ):
    sc=(d*d).sum(axis=1)
    assert np.isfinite(sc).all()
    r=np.zeros(len(typ),dtype=np.uint16)
    for t in (0,1):
        idx=np.flatnonzero(typ==t)
        order=np.argsort(sc[idx],kind='stable')
        r[idx[order]]=np.arange(1,len(idx)+1)
    return r
def write():
    from rank_run import start,where,ids,states
    out=Path('results/ranks');out.mkdir(exist_ok=True,parents=True)
    for t in states:
        rank=[];rels=[];half=[];hrel=[];part=[];ty=[]
        for k in ids:
            x,typ,L,_=start(t,k)
            ty.append(typ)
            part.append(np.ravel_multi_index(np.floor(8*(x%L)/L).astype(int).T,(8,8,8)))
            tree=cKDTree(x%L,boxsize=L)
            P=tree.query_pairs(1.64*L/16,output_type='ndarray')
            uv=np.vstack((P,P[:,::-1]))
            uv=uv[np.lexsort((uv[:,1],uv[:,0]))]
            a,b=uv.T
            assert (a!=b).all() and np.all(np.bincount(a,minlength=K)>0)
            deg=np.bincount(a,minlength=K)[:,None]
            for fac,m in [(1,24),(2,8)]:
                if fac==2 and k not in ids[:2]:continue
                rel=[];raw=[]
                for j in range(m):
                    with np.load(where((t,k,j,fac)),allow_pickle=False) as f:
                        d=f['disp']
                    assert d.shape==(K,3) and np.max(np.abs(d))<=L/2+1.e-12
                    totals=np.zeros_like(d);np.add.at(totals,a,d[b])
                    r=ranks(d-totals/deg,typ)
                    rel.append(r<=np.where(typ==0,1638,410))
                    raw.append(ranks(d,typ))
                (rank if fac==1 else half).append(raw)
                (rels if fac==1 else hrel).append(rel)
        np.savez_compressed(out/f"T{t}.npz",id=ids,cells8=np.asarray(part,np.uint16),
                            species=np.asarray(ty,np.uint8),rank=np.array(rank),half=np.array(half),
                            relative=np.packbits(rels,axis=-1),halfrel=np.packbits(hrel,axis=-1))
if __name__=="__main__":
    verify()
    write()

