"""Predefined descriptive checks on the same held-out starts, with matched resampling."""
from decisions import indexed,table,csvout,aggregate,k
from measure import scorevec,private,average_graph,grouped,summarize
from hard import rng
from release import collect,now
from pathlib import Path
import numpy as np
import json,sys

def effect(x):
    n=len(x);t=np.mean(x)
    ix=np.random.default_rng(231208).integers(n,size=(20000,n))
    a,b=np.quantile(np.mean(x[ix],axis=1),[.025,.975])
    return dict(mean=t,lo95=a,hi95=b,sd=np.std(x,ddof=1))

def associations(d,blocks,n):
    estimates=[];contrasts=[]
    for arm in ('MD','P','L','E2','E4'):
        for key in ('turnover','association','nearest_overlap','any_overlap','pairs_per_site'):
            x=np.array([r[key]for r in blocks[arm,'group']])
            assert len(x)==n and np.isfinite(x).all()
            estimates.append(dict(arm=arm,target=key,n=n,**effect(x)))
            if arm!='MD':
                y=np.array([r[key] for r in blocks['MD','group']])
                contrasts.append(dict(against=arm,estimand='MD_minus_arm',target=key,n=n,**effect(y-x)))
            if arm=='MD' and 'overlap'in key:assert np.all(x==0)
    csvout(d/'turnover-estimates.csv',estimates);csvout(d/'turnover-differences.csv',contrasts)
    print('group association and overlap',[(r['arm'],r['target'],round(r['mean'],4))for r in estimates if r['target'] in ('association','any_overlap')],flush=True)

def compare(tag,role,n,blocks):
    d=Path('results',tag,'test' if role=='test' else 'pilot','geometry')
    d.mkdir(parents=True,exist_ok=True)
    stats=[]
    for i in range(n):
        x,z,L,u,t=collect(int(tag[2:])/100,role,i,24)
        G=average_graph(x,L,nn=12)
        for arm,v in [('MD',u),('private',private(u,tag,role,i,'private'))]:
            for shift in [0.,.5]:
                c=k.cells_at((x+shift*L/3)%L,L,3)
                for view,s in [('raw',scorevec(v,z,c)),('cage',scorevec(v,z,c,G))]:
                    row=summarize(s)[0]
                    stats.append(dict(id=i,arm=arm,shift=shift,packing=0,view=view,**row))
                for seed in ([12]if shift else [12,13,14,15]):
                    s,p,y=grouped(x,v,L,c,seed=seed)
                    cond=np.linalg.cond(k.basis(x,L)[p])
                    row=summarize(s)[0]
                    assert cond.max()<1.e8 and row['M']>row['a1']
                    stats.append(dict(id=i,arm=arm,shift=shift,packing=seed,view='group',groups=len(p),condition=cond.max(),**row))
        if (i+1)%10==0:print(now(),tag,role,i+1,'starts',flush=True)
    csvout(d/'starts.csv',stats)
    rows=[]
    for arm,shift,seed,v in sorted({(r['arm'],r['shift'],r['packing'],r['view']) for r in stats}):
        s=[r for r in stats if (r['arm'],r['shift'],r['packing'],r['view'])==(arm,shift,seed,v)]
        assert len(s)==n
        if shift==0 and seed in (0,12):
            for key in ['W','D','Q','a1']:
                np.testing.assert_allclose([r[key] for r in s],[r[key] for r in blocks[arm,v]],rtol=1.e-11,atol=1.e-11)
        q=dict(arm=arm,shift=shift,packing=seed,view=v,n=n,**aggregate(s))
        if v=='group':
            q.update(mean_count=np.mean([r['groups']for r in s]),max_condition=max(r['condition']for r in s))
        rows.append(q)
    csvout(d/'sensitivity.csv',rows)
    print('MD sensitivity',[(r['shift'],r['packing'],r['view'],round(r['Xi'],4))for r in rows if r['arm']=='MD'],flush=True)

def run(tag,role='test'):
    assert tag in ['HS55','HS58'] and role in ('test','dev')
    folder=Path('results',tag,'test' if role=='test' else 'pilot')
    rec,_=indexed(folder);blocks=table(rec);n=len(rec)
    assert all((r['id'],r['role'])==(i,role) for i,r in enumerate(rec))
    if role=='test':
        assert (folder/'decision.json').exists()
        assert n==json.loads(Path('locks/confirmatory.json').read_text())[tag]['n']
        associations(folder,blocks,n)
    else:assert n==12
    compare(tag,role,n,blocks)
if __name__=='__main__':run(*sys.argv[1:])
