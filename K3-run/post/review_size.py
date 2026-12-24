"""Untrained larger systems. Read the released lag vectors, validate pair totals and limits.
Use Python with NumPy and the two review scripts. The 'export' option requires all original data.
"""
from pathlib import Path
import csv, hashlib, json, sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import verify_panel as vp
import verify_decisions as vd
out=Path('results/review/HS4700')
small=Path('results/review/HS58-test')
base=Path('results/HS4700/size')
views=['raw','cage','group']
def read(p):
    with p.open(encoding='utf-8',newline='')as f:return list(csv.DictReader(f))
def export():
    assert (base/'limits.json').exists()
    out.mkdir(exist_ok=True,parents=True)
    stamps={}
    t=None
    for i in range(16):
        d=Path('data/HS/58/size4700')/f'{i:03}'
        with np.load(d/'start.npz')as a:
            x,z,L=a['x'],a['types'],a['box']
        rows=[]
        for j in range(24):
            with np.load(d/f'nve/{j:02}.npz')as a:
                if t is None:t=a['times'][2]
                assert t==a['times'][2]
                rows.append(a['u'][2])
        p=out/f'vectors-{i:02}.npz'
        np.savez_compressed(p,x=x,z=z,L=L,t=t,u=np.array(rows))
        stamps[p.name]=hashlib.sha256(p.read_bytes()).hexdigest()
    (out/'vector-hashes.json').write_text(json.dumps(stamps,indent=1)+'\n')
def remeasure(i):
    p=out/f'vectors-{i:02}.npz'
    hashes=json.loads((out/'vector-hashes.json').read_text())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==hashes[p.name]
    with np.load(p,allow_pickle=False) as f:
        x,z,L,u=f['x'],f['z'],float(f['L']),f['u']
        assert u.shape==(24,4700,3) and np.bincount(z).tolist()==[1410,3290]
        with np.load(small/'structure-zero.npz')as s:assert s['t']==f['t']
    c=vp.partition(x,4,L)
    d=vp.distances(x,L)
    nn=np.argpartition(d,kth=12,axis=1)[:,:13]
    g=vp.pack(x,L,c,d)
    del d
    seed=int.from_bytes(hashlib.sha256(f'231223|HS4700|size4700|{i}|private'.encode()).digest()[:8],'little') or 1
    perm=np.random.default_rng(seed).permuted(np.tile(np.arange(24)[:,None],(1,len(x))),axis=0)
    measured=[r for r in read(base/'by-start.csv') if int(r['id'])==i]
    result={}
    for arm,v in [('MD',u),('private',u[perm,np.arange(len(x))])]:
        w=v-(v[:,nn].sum(2)-v)/12.
        for view,val,labels,box in [('raw',np.sum(v*v,axis=2),z,c),('cage',np.sum(w*w,axis=2),z,c),
                ('group',vp.residual(x,L,g,v),np.zeros(len(g),int),c[g[:,0]])]:
            a=vp.compute(val,labels,box)
            ref,=[r for r in measured if r['arm']==arm and r['view']==view]
            for key in ['W','D','Q','B_D','M','a1']:
                vp.same(float(ref[key]),np.mean(a[key]))
            if arm=='MD' and view!='cage':
                with np.load(base/f'size-{i:04}.npz')as rec:
                    for key in ['W','D','Q']:vp.same(a[key],rec[view+'_'+key])
                for key in ['W','D','Q','B_D','M','a1']:
                    result[view+'_'+key]=a[key]
    print('Verified release',i,'groups',len(g),flush=True)
    return result
def decisions():
    # Only requires the tabulated large-system records and the small-system review bundle.
    data={'ell':24}
    rows=read(base/'by-start.csv')
    small_data=np.load(small/'measurements.npz',allow_pickle=False)
    limits=json.loads((base/'limits.json').read_text())
    for r in limits['limits']:
        v=r['view']
        y=sorted((row for row in rows if row['arm']=='MD' and row['view']==v),key=lambda a:int(a['id']))
        assert [int(q['id'])for q in y]==list(range(16))
        for key in ('a1','M','B_D'):data[v+'_'+key]=np.array([float(t[key])for t in y])
        arr=[]
        for i in range(16):
            with np.load(base/f'size-{i:04}.npz')as b:
                arr.append([b[v+'_'+k]for k in ('W','Q','D')])
        for j,k in enumerate(('W','Q','D')):data[v+'_'+k]=np.array(arr)[:,j,:]
        vd.verify_bound(data,v,dict(r,excludes=r['lower']>r['criterion']),.05)
    g=np.random.default_rng(231247)
    def weights(n):
        idx=g.integers(n,size=(20000,n))
        return np.vstack([np.ones(n),np.array([np.bincount(t,minlength=n)for t in idx])])
    A=weights(16);B=weights(80)
    for r in read(base/'comparison.csv'):
        v=r['view']
        t=sorted((q for q in rows if q['arm']=='MD'and q['view']==v),key=lambda v:int(v['id']))
        W,D=[A@np.array([float(q[key])for q in t]) for key in ['W','D']]
        w,d=[B@small_data['mean_MD_'+v+'_'+key]for key in ['W','D']]
        ratio=W*d/(D*w)
        vp.same([ratio[0],*np.percentile(ratio[1:],[2.5,97.5])],[float(r[k])for k in ['ratio','lower95','upper95']])
    print('Reproduced both one-sided size limits and all 20,000-resample size comparisons.',flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    if 'export' in sys.argv[1:]:export()
    decisions()
    if '--all' in sys.argv[1:]:
        for i in range(16):remeasure(i)
