"""Evaluate the existing K3 finite bound on shared endpoints on the recorded geometries.
This uses the same ratio lower limits. It is not a new statistical test.
python post/endpoint_bound.py                   # numerical audit using supplied cell counts
python post/endpoint_bound.py --all             # recompute cell counts from vector packages
python post/endpoint_bound.py write             # build count tables from the original vectors
"""
from pathlib import Path
from fractions import Fraction
import csv,json,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from verify_panel import partition, star, same
dest=Path('results/endpoint-bound')
def collect_counts(tag):
    small=tag!='HS4700'
    folder=Path('results/review')/(tag+'-test/all'if small else tag)
    n,side,starts=(2000,3,80)if small else (4700,4,16)
    rows=[]
    for i in range(starts):
        path=folder/(f'structure-{i:03}.npz'if small else f'vectors-{i:02}.npz')
        with np.load(path,allow_pickle=False)as f:
            z=f['z']
            c=partition(f['x'],side,float(f['L']))
        assert z.shape==(n,)
        counts=np.asarray([np.bincount(c[z==x],minlength=side**3)for x in [0,1]])
        assert np.all(counts>0)
        rows.append(counts.tolist())
    return rows

def evaluate(tag,view,counts):
    small=tag!='HS4700'
    root=Path('results')/tag/('test' if small else 'size')
    ref,=[q for q in json.loads((root/'limits.json').read_text())['limits']if q['view']==view]
    keys=[view+'_'+k for k in ['W','D','Q']]
    n=len(counts)
    if small:
        with np.load(Path('results/review')/(tag+'-test')/'measurements.npz',allow_pickle=False)as f:
            w,d,q=[f[k]for k in keys]
            assert list(f['ids'])==list(range(80))
    else:
        a=[]
        for i in range(n):
            with np.load(root/f'size-{i:04}.npz',allow_pickle=False)as f:a.append([f[k]for k in keys])
        w,d,q=np.array(a).transpose(1,0,2)
    assert w.shape==d.shape==q.shape==(n,276)
    values=[]
    for i,m in enumerate(np.array(counts)):
        assert m.sum(axis=1).tolist()==([600,1400] if small else [1410,3290])
        # One whole group per ten particles per cell. A group is a single scored unit.
        occ=m if view=='raw' else m.sum(0,keepdims=True)//10
        per=[]
        for h,row in enumerate(occ):
            pop=int(row.sum());twolargest=int(np.sort(row)[-2:].sum())
            lam=int(round(star(row)*10**6))
            a=Fraction((pop+twolargest-2)*10**6,pop*lam)
            per.append((a,i,h))
        bound=max(per)
        assert np.all(q[i]>=-1.e-10)and np.all(q[i]<=d[i]*float(bound[0])+1.e-10)
        values.append(bound)
    a,i,h=max(values)
    same(ref['Xi'],w.sum()/d.sum());same(ref['F'],1-q.sum()/w.sum())
    lower=ref['lower']
    return dict(tag=tag,view=view,roster=n,alpha=.01 if small else .05,
        exact_bound=str(a),b_star=float(a),attained_by_id=i,unit=('group'if view=='group'else ['A','B'][h]),
        F=ref['F'],lower_Xi=lower,F_lower=1-float(a)/lower,number_of_pairs=q.size)

def check(tags,write=False,all_vectors=False):
    if write:dest.mkdir(exist_ok=True,parents=True)
    for tag in tags:
        src=dest/(tag+'-counts.json')
        if write:src.write_text(json.dumps(collect_counts(tag))+'\n',encoding='utf8')
        counts=json.loads(src.read_text())
        if all_vectors:assert collect_counts(tag)==counts
        assert len(counts)==(16 if tag=='HS4700'else 80)
        out=[evaluate(tag,v,counts)for v in ('raw','group')]
        p=dest/(tag+'.csv')
        if write:
            with p.open('w',encoding='utf8',newline='')as f:
                wr=csv.DictWriter(f,fieldnames=list(out[0]))
                wr.writeheader();wr.writerows(out)
        with p.open(encoding='utf8',newline='')as f:expected=list(csv.DictReader(f))
        assert len(expected)==len(out)
        for r,ref in zip(out,expected):
            for k,v in r.items():
                if isinstance(v,float):same(v,float(ref[k]))
                else:assert str(v)==ref[k]
            print(tag,r['view'],'b*',r['b_star'],'signed F',r['F'],'lower',r['F_lower'],flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    check([a for a in sys.argv[1:] if a.startswith('HS')]or ['HS58','HS55','HS4700'],
          write='write'in sys.argv,all_vectors='--all'in sys.argv)
