"""Build the standalone Chinese reading aid from G10's existing endpoint tables.

The user can inspect the first prespecified panel in each temperature group.
All aggregate accuracy summaries come from all panels. No model is fit.
Default output is a scratch directory to protect the reading edition.
"""
from pathlib import Path
import argparse, hashlib, numpy as np, csv, json, math
from fractions import Fraction
def read(name):
    with Path(name).open() as handle:return list(csv.DictReader(handle))
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def payload():
    source=Path('results/duo/tables.npz')
    summary={(r['T'],r['view'],int(r['m']),r['shift']):r for r in read('results/duo/summary.csv')}
    rows={(r['T'],int(r['id']),r['view'],int(r['m']),r['shift']):r for r in read('results/duo/start.csv')}
    assert len(rows)==1280 and len(summary)==40
    with np.load(source,allow_pickle=False) as z:
        normsA,normsB=z['a'],z['b']
        T,I,Z,L,O,C=[z[k] for k in ('T','id','S','layout','order','cells')]
    assert Z.shape==(64,20,30,30)
    assert np.max(np.abs(Z)) < 2**53
    data={}
    for t in ['044','056']:
        selected=np.flatnonzero(T==t)
        assert len(selected)==32
        first=selected[0]
        order=np.argsort(O[first])
        assert sorted(O[first].tolist())==list(range(30))
        records={}
        for j,(view,m,d) in enumerate(L):
            m=int(m)
            pop=summary[t,view,m,d]
            p=[]
            tied=ww=loss=0
            for i in selected:
                grid=Z[i,j]
                assert (grid.sum(axis=0)==0).all() and (grid.sum(axis=1)==0).all()
                best=grid==np.max(grid,axis=1,keepdims=True)
                diag=best[np.arange(30),np.argsort(O[i])]
                score=sum(Fraction(int(a),int(b)) for a,b in zip(diag,best.sum(axis=1)))
                row=rows[t,int(I[i]),view,m,d]
                assert Fraction(row['p_exact'])==score/30
                assert int(row['cells'])==C[i,j]
                p.append(score)
                tied+=int((best.sum(axis=1)>1).sum())
                cross=2*3277*819*sum(int(grid[r,c]) for r,c in enumerate(np.argsort(O[i])))
                loss+=cross
                ww+=819**2*sum(map(int,normsA[i,j]))+3277**2*sum(map(int,normsB[i,j]))+cross
            assert math.isclose(tied/32,float(pop['ties']),abs_tol=1e-13)
            assert math.isclose(np.mean(C[selected,j]),float(pop['cells']),abs_tol=1e-13)
            assert ww>=0
            if ww:assert math.isclose(loss/ww,float(pop['fraction']),abs_tol=1e-12)
            else:assert pop['fraction']=='' and loss==0
            assert abs(float(sum(p)/960)-float(pop['p']))<1e-12
            key=f'{view}_{m}_{d}'
            records[key]={'S':Z[first,j].tolist(),'good':float(sum(p)),'loss':float(pop['fraction']) if pop['fraction'] else None,'overlap':float(pop['cells']),
                          'single':float(p[0]),'ties':int(round(float(pop['ties'])*32))}
        data[t]={'start':int(I[first]),'truth':(1+order).tolist(),'records':records}
    return data,digest(source)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Python assertions must be enabled.')
    ap=argparse.ArgumentParser()
    ap.add_argument('--verify',action='store_true')
    args=ap.parse_args()
    data,source=payload()
    base=Path('code/explore_template.html').read_text()
    assert base.count('@@PAYLOAD@@')==1
    out=base.replace('@@PAYLOAD@@',json.dumps(data,separators=(',',':'))).replace('@@DIGEST@@',source)
    target=Path('build/Explore.html')
    if args.verify:
        target=Path('Explore.html')
        assert target.read_bytes()==out.encode()
    else:
        target.parent.mkdir(exist_ok=True)
        target.write_text(out)
    print('Recomputed tie-aware scores of 1280 tables, displayed 40 first-panel matrices.')
    print(target,len(out.encode()),digest(target))

