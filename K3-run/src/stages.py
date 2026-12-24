"""Lag and numerical diagnostics on the originally scheduled observation grid.
The descriptive perturbations never enter a delay choice or a primary test.
"""
from pathlib import Path
import numpy as np
from release import collect,setup,getlag,now
from measure import scorevec,average_graph,grouped,private,separate,summarize,relative
from pilot import aggregate,write_json,csvout
import k3_tools as k
import json,sys
def panel(x,z,L,u,G,c):
    g=k.geometry(z,c)
    return {name:summarize(a)[0] for name,a in [('raw',scorevec(u,z,c,geo=g)),('cage',scorevec(u,z,c,G,geo=g)),('group',grouped(x,u,L,c)[0])]}
def run(eta,role,first,end,check=False):
    tag='HS'+str(round(eta*100))
    out=Path('results',tag,('numerics' if check else role),'stages');out.mkdir(parents=True,exist_ok=True)
    stats=[];compare=[]
    for i in range(first,end):
        p=out/f'{i:03}.json'
        d,x,z,L=setup(eta,role,i)
        with np.load(d/'nve/00.npz')as f:times=f['times']
        if check:
            with np.load(d/'alt/00.npz')as f:np.testing.assert_array_equal(times,f['times'])
        cached=json.loads(p.read_text()) if p.exists()else None
        if cached is None or len(set(s['stage']for s in cached['stats']))!=len(times):
            c=k.cells_at(x,L,3);G=average_graph(x,L,nn=12)
            sets=[];cmp=[]
            assert times[2]==getlag(eta)
            for stage,time in enumerate(times):
                u=collect(eta,role,i,24,False,stage)[3]
                arms={'MD':u,'private':private(u,tag,role,i,'private'),'unpaired':separate(u,z,tag,role,i,'unpaired')}
                if check:
                    v=collect(eta,role,i,24,True,stage)[3]
                    arms['alternate']=v
                    for j in range(24):
                        with np.load(d/f'nve/{j:02}.npz')as a,np.load(d/f'alt/{j:02}.npz')as b:
                            np.testing.assert_array_equal(a['v'],b['v'])
                    cmp.append(dict(id=i,t=time,stage=stage,corr=np.sum(u*v)/np.linalg.norm(u)/np.linalg.norm(v),
                        rms=np.sqrt(np.mean((u-v)**2)),rmean=np.mean(np.linalg.norm(u,axis=-1)),rmean_alt=np.mean(np.linalg.norm(v,axis=-1)),
                        overlap=(np.linalg.norm(u,axis=-1)<=.3).mean(),overlap_alt=(np.linalg.norm(v,axis=-1)<=.3).mean()))
                for arm,data in arms.items():
                    views=panel(x,z,L,data,G,c) if arm!='unpaired' else dict(cage=summarize(scorevec(data,z,c,G))[0])
                    for view,rec in views.items():
                        sets.append(dict(id=i,t=time,stage=stage,arm=arm,view=view,**rec))
            if cached is not None:
                assert len(times)==4 and max(s['stage']for s in cached['stats'])==2
                assert cached['stats']==[s for s in sets if s['stage']<=2]
            write_json(p,dict(stats=sets,compare=cmp))
        rec=json.loads(p.read_text());stats.extend(rec['stats']);compare.extend(rec['compare'])
        if (i-first+1)%8==0:print(now(),role,i,'delays checked',flush=True)
    csvout(out/'starts.csv',stats)
    sums=[]
    for j,arm,v in sorted(set((a['stage'],a['arm'],a['view'])for a in stats)):
        a=[q for q in stats if q['stage']==j and q['arm']==arm and q['view']==v]
        assert [s['id']for s in a]==list(range(first,first+len(a)))
        assert len(a)==end-first or (j==3 and eta==.58)
        sums.append(dict(stage=j,arm=arm,view=v,t=a[0]['t'],starts=len(a),**aggregate(a)))
    csvout(out/'summary.csv',sums)
    if check:
        csvout(out/'pair-deltas.csv',compare)
        rows=[]
        for m in sums:
            if m['arm']!='MD':continue
            o=next(q for q in sums if q['arm']=='alternate' and q['stage']==m['stage'] and q['view']==m['view'])
            rows.append(dict(t=m['t'],stage=m['stage'],view=m['view'],**{key:o[key]/m[key]-1 for key in ('W','D','Xi')}))
        csvout(out/'relative.csv',rows)
        print('paired validation, stage 2',[(r['view'],r['W'],r['D']) for r in rows if r['stage']==2])
    print('MD Xi',[(v['view'],v['stage'],round(v['Xi'],3)) for v in sums if v['arm']=='MD'])
if __name__=='__main__':
    e,role,first,end=sys.argv[1:5]
    if role=='test':
        path=Path('results',f'HS{round(float(e)*100)}','test/decision.json')
        assert path.exists(),'record the frozen endpoint first'
    run(float(e),role,int(first),int(end),check=role=='val')
