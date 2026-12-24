"""Retrospective K3 pilots. Run each temperature and archive separately."""
from pathlib import Path
import csv,json,time,sys,os
import numpy as np
import k3_tools as k
from measure import *
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from hard import seed,rng

def outpath(group,key):
    out=Path('results')/group/key
    out.mkdir(parents=True,exist_ok=True)
    return out
def write_json(p,o):
    p=Path(p)
    p.with_suffix('.tmp').write_text(json.dumps(o,indent=1,allow_nan=False,default=lambda a:a.item() if hasattr(a,'item') else str(a)))
    p.with_suffix('.tmp').replace(p)
def csvout(p,rows):
    with Path(p).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
@lru_cache(None)
def g8ref(t):
    with np.load('data/replay/results/reserved/T'+t+'.npz') as f:
        return {k:f[k] for k in f.files}
@lru_cache(None)
def g10ref():
    return {(v['T'],int(v['id'])):v for v in csv.DictReader(open('data/replay/results/duo/start.csv')) if v['view']=='last' and v['m']=='4' and v['shift']=='none'}
@lru_cache(None)
def g6ref(t):
    with np.load('data/replay/results/ranks/T'+t+'.npz') as f:
        return {k:f[k] for k in f.files}
def g6data(group,t,i,h=1):
    root='contract-on' if group=='G6' else 'output'
    assert Path('results/g6-'+('on-' if group=='G6' else '')+'reproduction.json').exists()
    return np.stack([np.load(f'data/G6/{root}/{t}_id{i:03}_r{b:02}_d{h}.npz')['disp'] for b in range(24 if h==1 else 8)])
def ka_load(group,t,i):
    with np.load('data/'+('G6' if group.startswith('G6') else group)+f'/T{t}_{i}.npz',allow_pickle=False) as a:
        return a['x'],a['types'],float(a['box'][0]),g6data(group,t,i) if group.startswith('G6') else a['u'],float(a['lag']) if 'lag' in a else (73.2 if t=='04685' else 1.65)
def ka_reference(group,t,i,u,z,G,raw,summary):
    if group=='G8':
        ref=g8ref(t);a=list(ref['id']).index(i)
        for h,(inv,ab) in raw['integer'].items():
            np.testing.assert_array_equal(inv,ref['K'][a,h])
            np.testing.assert_array_equal(ab,ref['A'][a,h]+ref['B'][a,h])
        np.testing.assert_allclose(raw['W'],ref['W'][a].astype(float)/(819*3277)**2,rtol=1e-10)
        return dict(checked='exact K and A+B, W within 1e-10 relative')
    if group=='G10':
        ref=g10ref()[t,i]
        for r,j in [('AB','W'),('delta','loss'),('p','retrieval')]:
            np.testing.assert_allclose(float(ref[r]),summary[j],atol=1e-10)
        return dict(checked='W, reassignment and retrieval')
    if group.startswith('G6'):
        f=g6ref(t);idx=list(f['id']).index(i)
        def ranks(y):
            out=np.zeros(y.shape[:2],int)
            for ty in (0,1):
                s=np.square(y[:,z==ty]).sum(-1)
                out[:,z==ty]=1+np.argsort(np.argsort(s,axis=1,kind='stable'),axis=1)
            return out
        r=ranks(u)
        h=ranks(relative(u,G))<=np.where(z==0,1638,410)
        return dict(checked='rank and relative binary discrepancy counts',different_ranks=int((r!=f['rank'][idx]).sum()),different_relative=int((h!=np.unpackbits(f['relative'][idx],axis=-1)).sum()),comparisons=r.size)
    return {}
def pilot(group,t,i,x,z,L,u,lag,c=None,G=None,pack=True,extra=False):
    out=outpath(group,t)
    cache=out/f'{i}.json'
    if cache.exists():return json.loads(cache.read_text())
    assert len(x)==len(z)==u.shape[1] and u.shape[2]==x.shape[1] and len(u)%2==0
    if G is None:G=average_graph(x,L,cutoff=1.64*L/16) if group.startswith('G') and group!='GB' else average_graph(x,L,nn=6 if x.shape[1]==2 else 12)
    if c is None:c=k.cells_at(x,L,4)
    g=k.geometry(z,c)
    base=dict(group=group,state=t,id=i,lag=lag,n=len(z),launches=len(u),degree_min=int(np.diff(G.indptr).min()),degree_max=int(np.diff(G.indptr).max()))
    rows=[];arrays={};checked={}
    def put(name,s):
        stat,mask=summarize(s)
        rows.append(dict(**base,view=name,**stat))
        if mask is not None:arrays[name+'_hits']=mask
        if name in ('raw','cage','group'):
            for q in ('W','Q','D'): arrays[name+'_'+q]=s[q]
        return stat
    for name,v in [('MD',u),('private',None),('unpaired',None)]:
        if name=='private':v=private(u,group,t,i,'private')
        if name=='unpaired':v=separate(u,z,group,t,i,'unpaired')
        prefix='' if name=='MD' else name+'_'
        if name!='unpaired':
            raw=scorevec(v,z,c,geo=g,details=name=='MD')
            stat=put(prefix+'raw',raw)
            if name=='MD':checked=ka_reference(group,t,i,u,z,G,raw,stat)
        put(prefix+'cage',scorevec(v,z,c,G,geo=g))
        if pack and name!='unpaired':
            s,packs,y=grouped(x,v,L,c)
            put(prefix+'group',s)
            rows[-1].update(ngroups=len(packs),coverage=float(packs.size/len(x)))
    if group.startswith('G6') and i in (19,44):
        for label,v in [('paired',u[:8]),('half',g6data(group,t,i,2))]:
            put(label+'_raw',scorevec(v,z,c,geo=g));put(label+'_cage',scorevec(v,z,c,G,geo=g))
    with (out/f'{i}.npz').open('wb') as f:np.savez_compressed(f,**arrays)
    obj=dict(rows=rows,verification=checked)
    write_json(cache,obj)
    return obj
def aggregate(rows):
    names=('W','Q','D','R','retrieval','loss')
    means={q:float(np.mean([r[q]for r in rows])) for q in names if q in rows[0]}
    means['Xi']=means['W']/means['D']
    if 'Q' in means:means['F']=1-means['Q']/means['W']
    if 'loss' in means:means['frac']=means['loss']/means['W']
    means['a1']=max(r['a1']for r in rows)
    return means
def report(group,t,ids,permutation=True):
    out=outpath(group,t)
    data=[json.loads((out/f'{i}.json').read_text()) for i in ids]
    records=[r for f in data for r in f['rows']]
    csvout(out/'by-start.csv',records)
    blocks={}
    for r in records:blocks.setdefault(r['view'],[]).append(r)
    res=[];contrasts=[]
    for name,rows in blocks.items():
        params=dict(view=name,starts=len(rows),**aggregate(rows))
        if name in ('raw','cage') and permutation:
            hits=[]
            for r in rows:
                with np.load(out/str(str(r['id'])+'.npz')) as a:hits.append(a[name+'_hits'])
            params['permutation_tail']=permute_p(hits,key=group+t+name)
        res.append(params)
        if name in ('raw','cage','group'):
            ctl=blocks['private_'+name]
            assert [r['id']for r in ctl]==[r['id']for r in rows]
            X=np.array([[r['W'],r['D'],p['W'],p['D']]for r,p in zip(rows,ctl)])
            if len(rows)>=5:
                est=k.paired_log_interval(X,[1,-1,-1,1],alpha=.05)
                leave=X.sum(0)-X;ratio=leave[:,0]*leave[:,3]/(leave[:,1]*leave[:,2])
                est.update(loo_min=float(ratio.min()),loo_max=float(ratio.max()))
            else:est=dict(ratio=float(X[:,0].sum()*X[:,3].sum()/(X[:,1].sum()*X[:,2].sum())))
            contrasts.append(dict(view=name,**est))
    csvout(out/'summary.csv',res);csvout(out/'contrast.csv',contrasts)
    print(group,t,'starts',len(ids),'raw/cage/group Xi',[(r['view'],round(r['Xi'],4))for r in res],flush=True)
    print('MD/private',[(r['view'],round(r['ratio'],3),round(r.get('lower',float('nan')),3))for r in contrasts],flush=True)
    return res,contrasts
def ka(group,threads=2):
    for t in (['04685','056'] if group.startswith('G6') else ['044','056']):
        folder='G6' if group.startswith('G6') else group
        ids=sorted(int(p.stem.split('_')[-1]) for p in Path('data/'+folder).glob(f'T{t}_*.npz'))
        assert len(ids)==dict(G6=16,G8=40,G10=32)[folder]
        a=time.time()
        def one(i):return pilot(group,t,i,*ka_load(group,t,i))
        with ThreadPoolExecutor(threads) as pool:
            for j,obj in enumerate(pool.map(one,ids),1):
                if j%8==0:print(group,t,j,round(time.time()-a,2),flush=True)
        report(group,t,ids)
if __name__=='__main__':
    for name in sys.argv[1:]:ka(name)
