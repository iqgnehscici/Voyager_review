"""Paired timestep audit on the G6 starts without previous step-halved references."""
from g6 import initial,jobs,vel,dest,evolve,contract
from decisions import ci
from cross_audit import read
from prepare import now,digest,atomic,asjson
from measure import scorevec,summarize,average_graph
from concurrent.futures import ThreadPoolExecutor,as_completed
from pilot import csvout
from pathlib import Path
import k3_tools as k
import numpy as np
import json,sys,time
import hashlib

def run(t,i):
    x,z,L,T=initial(t,i)
    assert i not in (19,44) and len(z)==4096 and np.bincount(z).tolist()==[3277,819]
    assert all((t,i,j,2)not in jobs for j in range(24))
    out=Path('data/G6/extended');out.mkdir(exist_ok=True)
    main=[];half=[];evidence=[]
    for j in range(8):
        key=(t,i,j,1)
        v,vh=vel(key)
        q=dest(key)
        with np.load(q) as a:
            assert str(a['vh'])==vh
            orig=a['disp'];at=a['steps']*2
            assert at[-1]==(48800 if t=='04685'else 1100)
        path=out/f'{t}_id{i:03}_r{j:02}_d2.npz'
        if not path.exists():
            tic=time.perf_counter()
            X,stats,_=evolve(x,v,z,L,.0015,at)
            d=X[-1]-x;d-=L*np.rint(d/L)
            atomic(path,disp=d,stats=stats,vh=vh,steps=at,elapsed=time.perf_counter()-tic)
        with np.load(path) as b:
            assert str(b['vh'])==vh and np.array_equal(b['steps'],at)
            stats=b['stats']
            assert abs(stats[-1,3])<.002 and abs(stats[-1,4])<1.e-6 and np.isfinite(b['disp']).all()
            main.append(orig);half.append(b['disp'])
            evidence.append(dict(state=t,id=i,j=j,velocity=vh,main=digest(q),half=digest(path),
                max_drift=np.max(np.abs(stats[:,3])),max_com=np.max(np.abs(stats[:,4])),seconds=float(b['elapsed'])))
    G=average_graph(x,L,cutoff=1.64*L/16);c=k.cells_at(x,L,4)
    records=[]
    for view,g in [('raw',None),('cage',G)]:
        a=summarize(scorevec(np.array(main),z,c,g))[0]
        b=summarize(scorevec(np.array(half),z,c,g))[0]
        r=dict(state=t,id=i,view=view)
        for q in ['W','D','Xi','F','loss','retrieval']:
            r[q+'_main']=a[q];r[q+'_half']=b[q]
        records.append(r)
    return records,evidence

def main(w):
    if sys.platform=='win32':
        import psutil
        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    assert contract
    ref=read('results/g6-contract-on-digests.csv')
    assert len(ref)==800 and all(s['platform_normalized']=='True'for s in ref)
    check={r['file']:r['local_sha256']for r in ref}
    root=Path('results/step-extension');root.mkdir(exist_ok=True)
    sums=[];data=[];evidence=[]
    for t in ('056','04685'):
        ids=sorted({m[1]for m in jobs if m[0]==t and m[1]not in (19,44)})
        assert len(ids)==14
        with ThreadPoolExecutor(w) as pool:
            handles=[pool.submit(run,t,i)for i in ids]
            for count,u in enumerate(as_completed(handles),1):
                a,b=u.result();data.extend(a);evidence.extend(b)
                print(now(),t,count,14,'complete ID',a[0]['id'],flush=True)
        for item in evidence:
            f=dest((item['state'],item['id'],item['j'],1))
            assert item['main']==check[f.name]
        assert len({q['velocity']for q in evidence})==len(evidence)
        for view in ('raw','cage'):
            rows=sorted([v for v in data if v['state']==t and v['view']==view],key=lambda x:x['id'])
            assert [q['id']for q in rows]==ids
            for k0 in ('W','D','Xi'):
                if k0=='Xi':
                    x=[[r['W_half'],r['D_half'],r['W_main'],r['D_main']]for r in rows];co=[1,-1,-1,1]
                else:
                    x=[[r[k0+'_half'],r[k0+'_main']] for r in rows];co=[1,-1]
                cmp=ci(x,co,.05)
                sums.append(dict(state=t,view=view,target=k0,n=len(rows),relative=cmp['ratio']-1,**cmp))
        csvout(root/'by-start.csv',sorted(data,key=lambda v:(v['state'],v['id'],v['view'])))
        csvout(root/'launches.csv',sorted(evidence,key=lambda v:(v['state'],v['id'],v['j'])))
        csvout(root/'summary.csv',sums)
        print(t,'ratios',[(v['view'],v['target'],round(v['ratio'],4))for v in sums if v['state']==t],flush=True)
    assert len(evidence)==224 and len(data)==56
    asjson(root/'audit.json',dict(utc=now(),starts=28,pairs=len(evidence),largest_drift=max(a['max_drift']for a in evidence),
          largest_com=max(a['max_com']for a in evidence),velocity_count=len({a['velocity']for a in evidence})))
if __name__=='__main__':main(int(sys.argv[1]))
