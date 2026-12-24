"""Paired extension on the original twelve development chains only."""
from horizon import prefix,runlist,seed,velocities,getlag,hsdir,calc,atomic,now,overlap_check
from prepare import prepare,digest,asjson
from audit import fingerprint
from pathlib import Path
import json,sys,shutil,time
import numpy as np

def paths(i):
    assert 0<=i<12
    return hsdir(.58,'dev',i),Path('data/age/58/dev')/f'{i:03}'
def thermal(i):
    src,d=paths(i)
    d.mkdir(parents=True,exist_ok=True)
    assert d.resolve()!=src.resolve()
    for file in ('last.sph','nvt.npz'):
        if not (d/file).exists():shutil.copyfile(src/file,d/file)
    assert digest(d/'last.sph')==digest(src/'last.sph')
    with np.load(src/'nvt.npz') as a,np.load(d/'nvt.npz') as b:
        assert a['stats'].shape==(200,9)
        np.testing.assert_array_equal(a['stats'],b['stats'][:200])
        if len(b['stats'])==200:
            for name in ('x','v'):np.testing.assert_array_equal(a[name],b[name])
    prepare((.58,'dev',i,200000,500),d)
    with np.load(d/'nvt.npz')as f:
        s=f['stats']
        assert len(s)==400 and s[-1,0]==200000
        assert s[:,5].min()>=-1e-7 and s[:,4].max()<1e-7
    meta=json.loads((d/'nvt.json').read_text())
    assert not meta['flags'] and meta['crystal']<=.05
    xx=[json.loads(p.read_text())['crystal']for p in d.glob('block_*.json')]
    assert len(xx)==10 and max(xx)<=.05
    return d
def run(job):
    i,j=job
    src,d=paths(i)
    f=d/f'{j:02}.npz'
    if f.exists():return f
    with np.load(d/'start.npz')as record:
        x=record['x'];z=record['types'];L=float(record['box'])
        assert int(record['elapsed'])==200000
    with np.load(src/f'nve/{j:02}.npz')as original:
        v=original['v']
    np.testing.assert_array_equal(v,velocities(len(z),'HS',.58,'dev',i,'production',j))
    t=getlag(.58)*np.array([.01,.1,1.,3.])
    a=time.perf_counter()
    (u,s,b),_=prefix(x,z,L,v,t,False)
    atomic(f,v=v,u=u,stats=s,blocks=b,curve=calc(u,z),times=t[:3],elapsed=time.perf_counter()-a)
    return f
def evaluate():
    import k3_tools as k
    from measure import average_graph,scorevec,grouped,summarize
    from pilot import csvout
    from decisions import ci
    from stationarity import stats
    root=Path('results/age');root.mkdir(exist_ok=True)
    rows=[];launches=[];thermal_rows=[];keys=[]
    for i in range(12):
        src,d=paths(i)
        keys.extend(seed('HS',.58,'dev',i,'nvt',j)for j in range(200,400))
        with np.load(d/'nvt.npz')as f,np.load(src/'nvt.npz')as a:
            allstats=f['stats']
            np.testing.assert_array_equal(a['stats'],allstats[:200])
        for duration,path,last in [(100000,src,200),(200000,d,400)]:
            with np.load(path/'start.npz')as a:
                x,z,L=a['x'],a['types'],float(a['box'])
                assert duration==int(a['elapsed'])
            G=average_graph(x,L,nn=12)
            c=k.cells_at(x,L,3)
            info=json.loads((path/'nvt.json').read_text())
            vals=allstats[last-50:last].mean(0)
            thermal_rows.append(dict(id=i,age=duration,T=vals[1],P=vals[2],overlap_500=vals[6],Fs_500=vals[7],
               q6=info['q6'],crystal=info['crystal'],min_gap=info['min_gap'],pressure_shift=info['pressure_shift'],
               start_hash=digest(path/'start.npz'),parent=digest(src/'start.npz')))
            data=[];curves=[]
            for j in range(24):
                p=(src/'nve' if last==200 else d)/f'{j:02}.npz'
                with np.load(p)as f:
                    v=f['v'];u=f['u'];b=f['blocks']
                    np.testing.assert_array_equal(v,velocities(len(z),'HS',.58,'dev',i,'production',j))
                    np.testing.assert_array_equal(f['times'][:3],getlag(.58)*np.array([.01,.1,1.]))
                    np.testing.assert_array_equal(f['curve'],calc(u,z))
                    s=np.vstack([f['stats'],b[:,1:-1]])
                    assert abs(s[:,0]-1).max()<1.e-8 and s[:,1].max()<1.e-8 and s[:,5].max()<1e-7
                    gap=min(b[:,-1].min(),overlap_check(x+u[2],z,L))
                    assert gap>=-1e-7
                    data.append(u[2]);curves.append(f['curve'][2])
                    launches.append(dict(id=i,launch=j,age=duration,sha256=digest(p),velocity=fingerprint(v),
                      primary=fingerprint(u[2]),max_drift=abs(s[:,0]-1).max(),max_com=s[:,1].max(),
                      min_gap=gap,max_residual=s[:,5].max(),seconds=float(f['elapsed']),events=int(b[:,3].sum())))
            v=np.array(data);curve=np.mean(curves,axis=0)
            tests=dict(raw=scorevec(v,z,c),cage=scorevec(v,z,c,G),group=grouped(x,v,L,c)[0])
            for name,score in tests.items():
                a=summarize(score)[0]
                rows.append(dict(id=i,age=duration,view=name,overlap=curve[0],FsA=curve[1],**a))
                if last==200:
                    ref=json.loads(Path(f'results/HS58/pilot/dev-{i:04}.json').read_text())
                    r=next(x for x in ref['rows']if x['arm']=='MD'and x['view']==name)
                    for w in ('W','D','Q'):assert r[w]==a[w]
    assert len({q['velocity']for q in launches})==288
    assert len({q['primary']for q in launches})==576 and len(set(keys))==2400
    def pair(data,k):
        a,b=[np.array([r[k]for r in data if r['age']==v])for v in (100000,200000)]
        assert a.shape==b.shape==(12,)
        return a,b
    changes=[]
    for q,x,keys2 in [('NVT',thermal_rows,['T','P','overlap_500','Fs_500','q6','crystal']),
                      ('NVE',[r for r in rows if r['view']=='raw'],['overlap','FsA'])]:
        for k0 in keys2:
            a,b=pair(x,k0)
            changes.append(dict(phase=q,key=k0,initial=a.mean(),later=b.mean(),**stats(b-a)))
    ratios=[]
    for metric in ('raw','cage','group'):
        r=[x for x in rows if x['view']==metric]
        a,b=pair(r,'W');c,d=pair(r,'D')
        for label,X,co in [('W',np.c_[b,a],[1,-1]),('D',np.c_[d,c],[1,-1]),('Xi',np.c_[b,d,a,c],[1,-1,-1,1])]:
            est=ci(X,co,.05)
            ratios.append(dict(view=metric,quantity=label,relative=est['ratio']-1,**est))
    for n,data in [('nvt',thermal_rows),('launches',launches),('starts',rows),('differences',changes),('ratios',ratios)]:
        csvout(root/f'{n}.csv',data)
    csvout(root/'thermostat-keys.csv',[dict(key=j)for j in keys])
    report=dict(utc=now(),age=[100000,200000],chains=12,paired_launches=288,lag=getlag(.58),
       max_drift=max(q['max_drift']for q in launches),max_com=max(q['max_com']for q in launches),
       max_total_shift=max(abs(q['relative'])for q in ratios if q['quantity']in ('W','D')),
       overlap_change=next(q['delta']for q in changes if q['key']=='overlap'))
    report['warning']=bool(report['max_total_shift']>.05 or abs(report['overlap_change'])>.05)
    asjson(root/'summary.json',report);print(report,flush=True)
if __name__=='__main__':
    if sys.platform=='win32':
        import psutil
        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    if sys.argv[1]=='evaluate':evaluate()
    else:
        w=int(sys.argv[2])
        if sys.argv[1]=='thermal':
            a,b=map(int,sys.argv[3:5]) if len(sys.argv)>3 else (0,12)
            runlist(thermal,list(range(a,b)),w)
        elif sys.argv[1]=='launch':
            assert all((paths(i)[1]/'start.npz').exists() for i in range(12))
            runlist(run,[(i,j)for i in range(12)for j in range(24)],w)
        else:raise ValueError(sys.argv[1])
