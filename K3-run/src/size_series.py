"""Independent secondary size series under lock 27. Same physical lag, new trajectories."""
import os,sys,time,json,subprocess,csv
from pathlib import Path
import numpy as np
import k3_tools as k
from prepare import prepare,hsdir,asjson,seed,now,atomic,digest
from release import getlag,runlist,calc,velocities,setup,collect
from hard import read_sph,simulate,overlap_check
from horizon import prefix
from audit import launch as inspect_launch,fingerprint
from measure import average_graph,scorevec,grouped,summarize,private
from pilot import aggregate,write_json,csvout
from cross_audit import read,unique
from stationarity import stats
ROLE='size4700'
OUT=Path('results/HS4700')
EXE=Path('env/grow4700.exe').resolve()
N=4700
def build():
    root=Path('env/w64devkit/bin').resolve()
    src=Path('src/grow.c').read_text()
    assert src.count('#define N 2000')==1
    target=Path('env/grow4700.c')
    target.write_text(src.replace('#define N 2000','#define N 4700'))
    env={**os.environ,'PATH':str(root)+os.pathsep+os.environ['PATH']}
    subprocess.run([str(root/'gcc.exe'),'-O3','-march=native','-static',str(target),'-o',str(EXE),
                    '-std=gnu17','-Idata/hs-source'],check=True,env=env)
    print('size-specific growth',digest(EXE),flush=True)

def grow_run(i):
    assert 0<=i<16
    d=hsdir(.58,ROLE,i)
    d.mkdir(exist_ok=True,parents=True)
    p=d/'last.sph'
    j=seed('HS',.58,ROLE,i,'grow')%(2**32-1)+1
    if not p.exists():
        with (d/'growth.log').open('wb')as f:
            subprocess.run([str(EXE),str(j),'.58'],cwd=d,check=True,stdout=f,stderr=f,timeout=300)
    x,z,L=read_sph(p)
    assert len(z)==N and np.bincount(z).tolist()==[1410,3290]
    assert abs(np.pi/6.*((1-.15*z)**3).sum()/L**3-.58)<1.e-10
    overlap_check(x,z,L)
    return d

def check_growth():
    previous={seed('HS',e,r,i,'grow')%(2**32-1)+1 for e in (.55,.58)
      for r,a,b in [('dev',0,12),('train',12,64),('val',0,16),('test',0,160)]for i in range(a,b)}
    assert len(previous)==480
    rows=[]
    for i in range(16):
        d=grow_run(i)
        x,z,L=read_sph(d/'last.sph')
        j=seed('HS',.58,ROLE,i,'grow')%(2**32-1)+1
        assert j not in previous
        v=velocities(N,'numerical-size-check',i)
        profiles=[]
        for mode,skin,factor in [(1,.36,56.),(0,.30,39.)]:
            xx,vv,s=simulate(x%L,z,L,v,[.001,.01],mode=mode,skin=skin,factor=factor)
            profiles.append((xx,vv,s))
        delta=max(abs(a-b).max()for a,b in zip(profiles[0][:2],profiles[1][:2]))
        np.testing.assert_array_equal(profiles[0][2][:,2],profiles[1][2][:,2])
        assert delta<1.e-7
        rows.append(dict(id=i,seed=j,growth_sha=digest(d/'last.sph'),L=L,N=N,side=4,per_cell=N/64,
                         gap=overlap_check(x,z,L),short_queue_discrepancy=delta))
    for key in ['seed','growth_sha']:unique(rows,key)
    csvout(OUT/'growth.csv',rows)
    print('size growth and short trajectory checks',len(rows),'largest deviation',max(q['short_queue_discrepancy']for q in rows),flush=True)
def thermal(i):
    d=grow_run(i)
    return prepare((.58,ROLE,i,100000,500),d)
def structural_audit():
    rows=[];times=[]
    for i in range(16):
        d,x,z,L=setup(.58,ROLE,i)
        info=json.loads((d/'nvt.json').read_text())
        assert not info['flags'] and info['steps']==100000 and info['growth_sha256']==digest(d/'last.sph')
        assert len(z)==N and np.bincount(z).tolist()==[1410,3290]
        assert abs(np.pi/6.*((1-.15*z)**3).sum()/L**3-.58)<1.e-10
        with np.load(d/'nvt.npz')as f:
            s=f['stats']
            assert len(s)==200 and s[-1,0]==100000 and s[:,5].min()>=-1e-7 and s[:,4].max()<1e-7
            np.testing.assert_array_equal(x,f['x'])
        snap=[json.loads(p.read_text())for p in sorted(d.glob('block_*.json'))]
        assert len(snap)==21 and max(q['crystal']for q in snap)<=.05
        c=k.cells_at(x,L,4);g=k.geometry(z,c);a=k.groups(x,L,c,10,12);gc=c[a[:,0]]
        cond=np.linalg.cond(k.basis(x,L)[a]).max()
        h=k.geometry(np.zeros(len(gc),int),gc)
        assert len(np.unique(a))==a.size and np.all(c[a]==gc[:,None])
        assert cond<1.e8 and g['a1']<g['M'] and h['a1']<h['M']
        rows.append(dict(id=i,n=N,side=4,start_hash=fingerprint(x),geometry_SHA=digest(d/'start.npz'),
          growth_hash=digest(d/'last.sph'),growth_seed=seed('HS',.58,ROLE,i,'grow')%(2**32-1)+1,
          a1=g['a1'],a1_group=h['a1'],max_condition=cond,coverage=a.size/len(x),n_groups=len(a),
          T=info['temperature'],pressure_shift=info['pressure_shift'],xtal=info['crystal'],max_xtal=max(q['crystal']for q in snap),
          q6=info['q6'],Sn=info['Sn'],Sc=info['Sc'],min_gap=overlap_check(x,z,L),max_error=s[:,4].max(),
          NVT_events=int(s[:,3].sum()),NVT_seconds=s[:,8].sum()))
        for j,key in [(1,'T'),(2,'P'),(6,'overlap_500'),(7,'Fs_500')]:
            times.append(dict(id=i,target=key,third=s[100:150,j].mean(),fourth=s[150:,j].mean()))
        for key in ['q6','Sn','Sc','crystal']:
            v=[q[key]for q in snap[-10:]]
            times.append(dict(id=i,target=key,third=np.mean(v[:5]),fourth=np.mean(v[5:])))
    for key in ['growth_seed','growth_hash','geometry_SHA','start_hash']:unique(rows,key)
    csvout(OUT/'preparations.csv',rows);csvout(OUT/'stationarity.csv',times)
    csvout(OUT/'changes.csv',[dict(metric=t,**stats(np.array([q['fourth']-q['third']for q in times if q['target']==t])))
                                for t in sorted(set(q['target']for q in times))])
    print(now(),'larger systems audited',len(rows),'a1',max(q['a1']for q in rows),'condition',max(q['max_condition'] for q in rows),flush=True)
def launch(job):
    i,j=job
    d,x,z,L=setup(.58,ROLE,i)
    p=d/f'nve/{j:02}.npz';p.parent.mkdir(exist_ok=True)
    v=velocities(N,'HS',.58,ROLE,i,'production',j)
    if p.exists():
        with np.load(p)as f:np.testing.assert_array_equal(v,f['v'])
        return p
    a=time.perf_counter()
    t=getlag(.58)*np.array([.01,.1,1.,3.])
    (u,s,b),_=prefix(x,z,L,v,t,False)
    atomic(p,v=v,u=u,times=t[:3],stats=s,blocks=b,curve=calc(u,z),elapsed=time.perf_counter()-a)
    return p
def audit():
    from cross_audit import read
    prior=read('results/integrity/complete-velocity-manifest.csv')
    raw=[r for r in prior if r['arm']!='alt']
    structures=read('results/integrity/complete-preparations.csv')
    for key in ['growth_seed','growth_hash','geometry_SHA','start_hash']:
        unique(read(OUT/'preparations.csv')+structures,key)
    rows=[inspect_launch(.58,ROLE,i,j,'nve')for i in range(16)for j in range(24)]
    for k0 in ('velocity_sha','velocity_seed','file_sha'):
        assert not {r[k0]for r in prior}&{str(r[k0])for r in rows}
        unique(rows,k0)
    unique(rows,'response_sha')
    keys=[int(q['velocity_seed'])for q in raw+rows]
    for r in structures+[dict(eta=.58,role=ROLE,id=i)for i in range(16)]:
        e=float(r['eta']);role=r['role'];i=int(r['id'])
        keys.append(seed('HS',e,role,i,'nvt-init'))
        keys.extend(seed('HS',e,role,i,'nvt',q)for q in range(100 if e==.55 else 200))
    keys.extend(int(r['key']) for r in read('results/age/thermostat-keys.csv'))
    assert len(set(keys))==len(keys)
    csvout(OUT/'launches.csv',rows)
    meta=dict(utc=now(),starts=16,velocity_keys=len(rows),all_unique_seeds=len(keys),overlap=np.mean([r['main_overlap']for r in rows]),
        max_energy=max(r['energy_drift']for r in rows),com=max(r['com_speed']for r in rows),gap=min(r['endpoint_gap']for r in rows),
        elapsed=sum(r['seconds'] for r in rows),events=sum(r['events']for r in rows))
    asjson(OUT/'audit.json',meta)
    print(meta,flush=True)
def results():
    assert (OUT/'audit.json').exists()
    small=Path('results/HS58/test')
    root=OUT/'size';root.mkdir(exist_ok=True)
    pairs={v:[]for v in ('raw','group')}
    stats=[]
    for i in range(16):
        x,z,L,u,t=collect(.58,ROLE,i,24)
        c=k.cells_at(x,L,4);G=average_graph(x,L,nn=12)
        records=[]
        for arm,v in [('MD',u),('private',private(u,'HS4700',ROLE,i,'private'))]:
            for view,r in [('raw',scorevec(v,z,c)),('cage',scorevec(v,z,c,G)),('group',grouped(x,v,L,c)[0])]:
                if arm=='MD' and view in pairs:pairs[view].append(r)
                records.append(dict(arm=arm,view=view,**summarize(r)[0]))
        stats.extend(dict(id=i,**r)for r in records)
        write_json(root/f'size-{i:04}.json',dict(id=i,role=ROLE,rows=records))
        np.savez_compressed(root/f'size-{i:04}.npz',**{key+'_'+a:rows[-1][a] for key,rows in pairs.items()for a in ('W','D','Q')})
    csvout(root/'by-start.csv',stats)
    sums=[]
    for arm in ('MD','private'):
        for view in ('raw','cage','group'):
            r=[q for q in stats if q['arm']==arm and q['view']==view]
            sums.append(dict(arm=arm,view=view,starts=16,**aggregate(r)))
    csvout(root/'summary.csv',sums)
    limits=[]
    for v,p in pairs.items():
        a=max(r['a1']for r in p);crit=11*a/9 if v=='raw'else 1.
        limits.append(dict(view=v,criterion=crit,lower=k.lower_xi(p,24,.05),**k.test_xi(p,24,threshold=crit)))
    meta=json.loads((OUT/'audit.json').read_text())
    little=json.loads((small/'limits.json').read_text())
    rs=np.random.default_rng(231247)
    ids1=rs.integers(16,size=(20000,16))
    ns=little['limits'][0]['starts'];ids2=rs.integers(ns,size=(20000,ns))
    ratios=[]
    for v in ('raw','cage','group'):
        def take(r,idx):
            r=sorted([a for a in r if a['arm']=='MD'and a['view']==v],key=lambda q:int(q['id']))
            X=np.array([[t['W'],t['D']]for t in r],float)
            assert len(X)==idx.shape[1]
            y=X[idx].sum(1)
            return X[:,0].sum()/X[:,1].sum(),y[:,0]/y[:,1]
        x,q=take(stats,ids1);y,p=take(read(small/'by-start.csv'),ids2)
        lo,hi=np.quantile(q/p,[.025,.975])
        ratios.append(dict(view=v,large=x,small=y,ratio=x/y,lower95=lo,upper95=hi))
    csvout(root/'comparison.csv',ratios)
    a=meta['overlap'];b=little['overlap']
    answer=dict(large_overlap=a,small_overlap=b,stage_matched=.45<=a<=.55 and .45<=b<=.55 and abs(a-b)<=.05,limits=limits)
    write_json(root/'limits.json',answer)
    print(answer,ratios,flush=True)
if __name__=='__main__':
    if sys.platform=='win32':
        import psutil
        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    OUT.mkdir(parents=True,exist_ok=True)
    job=sys.argv[1]
    if job=='check':
        build();check_growth()
    elif job=='thermal':
        assert (OUT/'growth.csv').exists()
        runlist(thermal,list(range(16)),int(sys.argv[2]))
        structural_audit()
    elif job=='launch':
        assert (OUT/'preparations.csv').exists() and Path('locks/confirmatory.json').exists()
        runlist(launch,[(i,j)for i in range(16)for j in range(24)],int(sys.argv[2]))
    elif job=='results':audit();results()
    else:raise ValueError(job)
