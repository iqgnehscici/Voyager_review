"""Same graph and one-species map distributions with and without cross-species reuse of vectors."""
from measure import average_graph,private,relative,pair_stats
from phase import source
from pilot import write_json,csvout
from pathlib import Path
import numpy as np,sys,json,time
def pairing(u,z,c):
    maps={};_,cell=np.unique(c,return_inverse=True)
    ss=(u*u).sum(-1)
    for t in np.unique(z):
        take=z==t;idx=cell[take];n=len(idx)
        order=np.argsort(ss[:,take],axis=1,kind='stable')
        weight=np.arange(n)+.5
        maps[t]=np.array([np.bincount(idx[row],weights=weight,minlength=cell.max()+1)for row in order])/n
    p,loss,h,ties=pair_stats(maps)
    full=sum(maps.values())
    w=2*np.square(full-full.mean(0)).sum()/(len(u)-1)
    return dict(retrieval=p,loss=loss,W=w,frac=loss/w,ties=ties)
def decoupled(G,z,U,V):
    # Use U(A) and V(B) for the A filter, and U(B) and V(A) for the B filter.
    left=z==0
    assert np.array_equal(np.unique(z),[0,1])
    a=U.copy();a[:,~left]=V[:,~left]
    b=relative(a,G)
    a[:,~left]=U[:,~left];a[:,left]=V[:,left]
    b[:,~left]=relative(a,G)[:,~left]
    return b
def setup(tag):
    if tag=='HSpub':return '10000',[1001],32
    if tag=='G8':
        root=Path('results/G8/044')
        return '044',sorted(int(p.stem)for p in root.glob('*.json')if p.stem.isdigit()),8
    if tag in ['HS55','HS58']:
        assert Path('results',tag,'test','decision.json').exists()
        return 'test',list(range(json.loads(Path('locks/confirmatory.json').read_text())[tag]['n'])),8
    raise KeyError(tag)
def check_initial(tag,state,i,rows):
    root=Path('results',tag,state)
    fresh=state=='test'
    rec=json.loads((root/(f'test-{i:04}.json'if fresh else str(i)+'.json')).read_text())
    for row in rows[:2]:
        name=row['view']
        x=next(t for t in rec['rows'] if (t['view']==name and t['arm']=='private'if fresh else t['view']=='private_'+name))
        np.testing.assert_allclose([row[k]for k in ('W','loss','retrieval')],[x[k] for k in ('W','loss','retrieval')],atol=1.e-9,rtol=1.e-12)
def run(tag):
    state,ids,reps=setup(tag)
    dest=Path('results',tag,state,'pairing-filter')
    dest.mkdir(exist_ok=True,parents=True);records=[]
    start=time.time()
    for i in ids:
        path=dest/f'{i}.json'
        if not path.exists():
            x,z,L,u,G,c=source(tag,state,i)
            rows=[];l=len(u)
            for j in range(reps+1):
                key=(tag,state,i,'private')
                first=private(u,*key)if j==0 else private(u,*key,'repeat',j)
                second=private(u,*key,'independent',j)
                for v,a in [('raw',first),('cage',relative(first,G)),('copy',decoupled(G,z,first,second))]:
                    rows.append(dict(id=i,ell=l,repeat=j,view=v,**pairing(a,z,c)))
                if j==0:check_initial(tag,state,i,rows)
                if tag=='HSpub' and j%4==0:print(tag,j,'seconds',round(time.time()-start,2),flush=True)
            write_json(path,rows)
        records.extend(json.loads(path.read_text()))
    csvout(dest/'starts.csv',records);panels=[]
    for j in range(reps+1):
        for name in ('raw','cage','copy'):
            a=[r for r in records if r['repeat']==j and r['view']==name]
            assert len(a)==len(ids)
            h={t:np.mean([r[t]for r in a])for t in ['retrieval','W','loss']}
            panels.append(dict(repeat=j,view=name,**h,frac=h['loss']/h['W']))
    csvout(dest/'assignments.csv',panels);summary=[]
    for name in ('raw','cage','copy'):
        a=[r for r in panels if r['view']==name and r['repeat']!=0]
        r0=next(r for r in panels if r['view']==name and r['repeat']==0)
        out=dict(view=name,n_starts=len(ids),additional_draws=reps,chance=1/records[0]['ell'],original=r0['retrieval'])
        for t in ['retrieval','W','loss','frac']:
            b=[r[t] for r in a];out.update({t:np.mean(b),t+'_min':min(b),t+'_max':max(b)})
        summary.append(out)
        print(tag,name,'new assignments',reps,round(out['retrieval'],5),round(out['retrieval_min'],5),round(out['retrieval_max'],5),'loss/W',round(out['frac'],5),flush=True)
    csvout(dest/'summary.csv',summary)
if __name__=='__main__':
    for case in sys.argv[1:]:run(case)
