"""Extend the dense calibration only when a designated crossing is missing. No main releases."""
from release import *
from pilot import csvout
from audit import fingerprint
from pathlib import Path

def read(extra=False):
    a=[];seeds=set()
    for i in range(12):
        d=hsdir(.58,'dev',i)
        c=[]
        for j in range(2):
            with np.load(d/f"{'extracal'if extra else 'cal'}{j}.npz")as f:
                if a or c:np.testing.assert_array_equal(times,f['times'])
                times=f['times'];c.append(f['curve'])
                seeds.add(fingerprint(f['v']))
        a.append(np.mean(c,axis=0))
    assert len(seeds)==24
    return times,np.array(a),seeds

def up(job):
    i,j=job
    d,x,z,L=setup(.58,'dev',i)
    path=d/f'extracal{j}.npz'
    with np.load(d/f'cal{j}.npz')as f:
        ts=f['times'];old=f['curve'];v=f['v'];bd=f['blocks'];stat=f['stats']
    np.testing.assert_array_equal(v,velocities(len(z),'HS',.58,'dev',i,'calibration',j))
    assert ts[-1]==6000 and len(ts)==101
    tau=np.r_[ts,np.geomspace(6000,12000,13)[1:]]
    if not path.exists():
        a=time.perf_counter();u,s,b=integrate(x,z,L,v,tau)
        curve=calc(u,z)
        np.testing.assert_array_equal(curve[:len(ts)],old)
        np.testing.assert_array_equal(s[:len(ts)],stat)
        np.testing.assert_array_equal(b[:len(bd)],bd)
        atomic(path,times=tau,v=v,curve=curve,stats=s,blocks=b,elapsed=time.perf_counter()-a)
    with np.load(path)as f:
        np.testing.assert_array_equal(f['curve'][:len(ts)],old)
        np.testing.assert_array_equal(f['v'],v)
        np.testing.assert_array_equal(f['blocks'][:len(bd)],bd)
        np.testing.assert_array_equal(f['stats'][:len(ts)],stat)
        np.testing.assert_array_equal(f['times'],tau)
    return path

def picks(times,y):
    avg=y.mean(0)
    t=crossing(times,avg[:,0],.50);tau=crossing(times,avg[:,1],1/np.e)
    loo=[crossing(times,(12*avg[:,0]-w[:,0])/11,.5)for w in y]
    return t,tau,loo

def lock(n):
    times,y,seeds=read()
    t,tau,loo=picks(times,y)
    print(now(),'Initial brackets',t,tau,loo,flush=True)
    if t and tau:
        assert tau<=10000
        return cal_report(.58)
    runlist(up,[(i,j)for i in range(12)for j in range(2)],n)
    ext,u,other=read(True)
    assert seeds==other
    te,fs,leave=picks(ext,u)
    print(now(),'Extended brackets',te,fs,leave,flush=True)
    assert (not t or t==te)and(not tau or tau==fs)
    rs=[]
    for i in range(12):
        for j in range(2):
            d=hsdir(.58,'dev',i);p=d/f'extracal{j}.npz'
            with np.load(p)as f:
                bl=f['blocks'];stats=np.vstack([bl[:,1:-1],f['stats']])
                rs.append(dict(id=i,launch=j,hash=digest(p),original_sha=digest(d/f'cal{j}.npz'),same_prefix=True,
                               seconds=float(f['elapsed']),events=int(bl[:,3].sum()),max_drift=abs(stats[:,0]-1).max(),
                               max_com=stats[:,1].max(),max_error=stats[:,5].max(),min_gap=min(bl[:,-1].min(),stats[:,4].min())))
    csvout('results/HS58/quality/dev-extra-cal.csv',rs)
    np.savetxt('results/eta58-calibration.csv',np.c_[ext,np.mean(u,axis=0)],delimiter=',',
               header='time,overlap,FsA,mean_length,mean_A,mean_B',comments='')
    assert te and fs and fs<=10000,(te,fs)
    p=Path('locks/eta58-lag.json')
    if p.exists():assert json.loads(p.read_text())['tstar']==te
    else:asjson(p,dict(utc=now(),eta=.58,tstar=te,fsA=fs,loo=leave,starts=12,launches=2,
        seed_sha=sorted(seeds),extended=True,original_t=t,original_fsA=tau,original_loo=loo))
    return te
if __name__=='__main__':
    if sys.platform=='win32':
        import psutil
        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    if sys.argv[1]=='collect':
        n=int(sys.argv[2])
        runlist(calibrate,[(.58,'dev',i,j) for i in range(12)for j in range(2)],n)
    else:lock(int(sys.argv[1]))
