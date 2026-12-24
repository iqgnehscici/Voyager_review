"""Separate conventional variance of overlap from the rank costs. Same starts and trajectories."""
from pathlib import Path
import numpy as np
import sys,json,csv
from release import collect
from pilot import csvout
from decisions import indexed,ci
import k3_tools as k

def decompose(a,c):
    n=a.shape[1];l=len(a)
    local=a.var(0,ddof=1).mean()
    q=a.mean(1)
    chi=n*q.var(ddof=1)
    ncell=np.array([np.bincount(c,weights=row)for row in a])
    regional=ncell.var(0,ddof=1).sum()/n
    np.testing.assert_array_equal(ncell.sum(1),a.sum(1))
    # Direct centered projection, computed before summing within cells.
    y=a-a.mean(0)
    np.testing.assert_allclose((y.sum(1)**2).sum()/n/(l-1),chi)
    np.testing.assert_allclose((y*y).sum()/n/(l-1),local)
    return dict(launches=l,N=n,overlap=q.mean(),private=local,chi4_iso=chi,chi_cells=regional,
                excess=chi-local,cell_excess=regional-local,cross_cell=chi-regional)

def run(tag,role='test'):
    assert tag in ('HS55','HS58') and role in ['test','dev']
    e=int(tag[2:])/100
    d=Path('results',tag,role if role=='test'else 'pilot')
    root=d/'overlap';root.mkdir(exist_ok=True)
    assert (d/'limits.json').exists()
    rec,files=indexed(d)
    with Path('results',tag,'quality',role+'-nve.csv').open() as f:curves=list(csv.DictReader(f))
    assert 24*len(rec)==len(curves)
    if role=='test':
        assert (d/'receipt.json').exists()
        assert len(rec)==json.loads(Path('locks/confirmatory.json').read_text())[tag]['n']
    rows=[]
    for i,p in enumerate(files):
        assert (rec[i]['id'],rec[i]['role'])==(i,role)
        x,z,L,u,t=collect(e,role,i,24)
        c=k.cells_at(x,L,3)
        b=np.linalg.norm(u,axis=-1)<=.30
        np.testing.assert_array_equal(b.mean(1),[float(r['main_overlap']) for r in curves[i*24:i*24+24]])
        rows.append(dict(id=i,arm='MD',near_rounding=0,**decompose(b,c)))
        if role=='test':
            with np.load(p) as f:
                for a in ('P','S','L','E2','E4','vector'):
                    l=f[a+'_length']
                    assert l.shape==(256,2000) and l.dtype==np.float32
                    rounding=(abs(l-.30)<=np.spacing(np.float32(.3))).sum()
                    rows.append(dict(id=i,arm=a,near_rounding=rounding,**decompose(l.astype(float)<=.30,c)))
    csvout(root/'by-start.csv',rows)
    means=[];ratios=[]
    for arm in dict.fromkeys(r['arm']for r in rows):
        a=[q for q in rows if q['arm']==arm]
        vals={name:np.array([r[name] for r in a])for name in ['overlap','chi4_iso','chi_cells','private','excess','cell_excess','cross_cell']}
        avg={q:v.mean()for q,v in vals.items()}
        n=a[0]['N'];l=a[0]['launches']
        assert all(v['N']==n and v['launches']==l for v in a)
        structural=n*vals['overlap'].var(ddof=1)-avg['chi4_iso']/l
        summary=dict(arm=arm,starts=len(a),launches=l,**avg,chi4_config=structural,chi4_total=structural+avg['chi4_iso'],
                     near_rounding=sum(q['near_rounding']for q in a),regional_over_private=avg['chi_cells']/avg['private'],
                     overall_over_private=avg['chi4_iso']/avg['private'])
        means.append(summary)
        if arm=='MD':md=vals
        else:
            for key in ['chi4_iso','chi_cells','private']:
                r=ci(np.stack([vals[key],md[key]],axis=1),[1,-1],alpha=.05)
                ratios.append(dict(arm=arm,measure=key,**r))
        for key in ['chi4_iso','chi_cells']:
            r=ci(np.stack([vals[key],vals['private']],axis=1),[1,-1],alpha=.05)
            ratios.append(dict(arm=arm,measure=key+'_over_private',**r))
    csvout(root/'summary.csv',means);csvout(root/'intervals.csv',ratios)
    print(tag,role,'restricted, cell, independent, config',[(q['arm'],*[round(q[k],4) for k in ('chi4_iso','chi_cells','private','chi4_config')])for q in means])
if __name__=='__main__':run(*sys.argv[1:])
