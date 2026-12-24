"""Multiple reductions of the same data are consistency tests, never separate evidence."""
import csv,json,sys
from pathlib import Path
from pilot import write_json,csvout,aggregate
import numpy as np
def data(p):
    with Path(p).open(encoding='utf8')as f:return list(csv.DictReader(f))
def vals(row):
    return np.array([float(row[c])for c in ['W','D','Q','Xi','F']+(['frac','retrieval','loss']if row['view']!='group' else [])])
def gb(tag):
    t=tag[2:]
    n=150 if tag=='GB23'else 1500
    old=Path('results','GB',t+('-40-test' if t=='23'else '-05-test'))
    now=Path('results',tag,'test')
    orig={(r['id'],r['view']):r for r in data(old/'by-start.csv') if r['view']in ['raw','cage','group']}
    new={(r['id'],r['view']):r for r in data(now/'by-start.csv') if r['arm']=='MD' and r['view']in ['raw','cage','group']}
    assert len(orig)==len(new)==3*n and orig.keys()==new.keys()
    delta=[]
    for k in orig:
        a,b=vals(orig[k]),vals(new[k]);np.testing.assert_allclose(a,b,atol=1.e-11,rtol=1.e-12)
        delta.append(np.max(abs(a-b)))
    print(tag,len(delta),'views share the same MD inputs','maximum difference',max(delta))
    write_json(now/'same-input.json',dict(tag=tag,MD_starts=n,views=3,maximum_difference=max(delta)))
def g6():
    result=[]
    for tag in ('G6','G6off'):
        for t in ('04685','056'):
            root=Path('results',tag,t)
            obj=[json.loads(v.read_text())for v in root.glob('*.json')if v.stem.isdigit()]
            assert len(obj)==16
            q={key:sum(z['verification'][key] for z in obj)for key in ('different_ranks','different_relative','comparisons')}
            if tag=='G6':assert q['different_ranks']==q['different_relative']==0
            main={x['view']:x for x in data(root/'summary.csv')}
            for name in ('raw','cage'):
                base,other=main['paired_'+name],main['half_'+name]
                row=dict(build=tag,t=t,view=name,levels=int(base['starts']),matched_per_start=8,**q)
                for col in ('W','D','Xi','F','frac','retrieval'):
                    row[col]=float(main[name][col])
                    row[col+'_same']=float(base[col])
                    row[col+'_half']=float(other[col])
                    row[col+'_change']=float(other[col])/float(base[col])-1
                result.append(row)
                print(tag,t,name,'differences',q['different_ranks'],q['different_relative'],'W,D,Xi pct on 2x8',*[round(100*row[k+'_change'],3) for k in ('W','D','Xi')])
    csvout('results/g6-sensitivity.csv',result)
if __name__=='__main__':
    for case in sys.argv[1:]:
        if case=='G6':g6()
        elif case.startswith('GB'):gb(case)
        else:raise ValueError(case)
