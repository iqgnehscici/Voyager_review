"""Stop at the first ordinary 500-unit block end after t*. Continue the identical orbit if scheduled.
Only extra frames after t* may differ in availability. No test statistic is computed by this module.
"""
from release import *
import math

def advance(x,z,L,v,times,elapsed,total,alternate,stop=None):
    settings=dict(skin=.30,mode=0,factor=39.) if alternate else dict(skin=.36,mode=1,factor=56.)
    u=[];diag=[];blocks=[];target=times[-1] if stop is None else stop
    assert elapsed<times[0]<=times[-1]<=target
    while elapsed<target:
        end=min(target,elapsed+500.)
        pts=times[(times>elapsed)&(times<=end)]
        tt=pts if len(pts) and pts[-1]==end else np.r_[pts,end]
        X,V,S=simulate(x,z,L,v,tt-elapsed,**settings)
        dx=X-x
        for h in dx[:len(pts)]:u.append(h+total)
        diag.extend(S[:len(pts)])
        total+=dx[-1]
        x=X[-1]%L;v=V[-1]
        gap=overlap_check(x,z,L)
        blocks.append(np.r_[end,S[-1],gap])
        elapsed=end
    u=np.asarray(u)
    assert len(u)==len(times) and np.linalg.norm(u.mean(1),axis=-1).max()<1.e-6
    return (u,np.asarray(diag),np.asarray(blocks)),(x,v,elapsed,total)

def prefix(x,z,L,v,times,alt):
    stop=500.*math.ceil(times[2]/500.)
    assert times[2]<=stop<times[3]
    return advance(x,z,L,v,times[:3],0.,np.zeros_like(x),alt,stop)

def suffix(x,z,L,v,times,alt,stored):
    x1,v1,elapsed,total=stored
    return advance(x1,z,L,v1,times[3:],float(elapsed),total.copy(),alt)[0]

def launch(jb):
    eta,role,i,j,alt,stage=jb
    assert eta==.58 and stage in ('primary','late')
    t=getlag(eta);times=t*np.array([.01,.1,1.,3.])
    if role=='test':
        f=json.loads(Path('locks/confirmatory.json').read_text())
        assert i in f['HS58']['ids'] and j<24 and t==f['HS58']['lag'] and not alt
        if stage=='late':assert i in f['HS58']['late_ids']
    d,x,z,L=setup(eta,role,i)
    p=d/('alt' if alt else 'nve')/f'{j:02}.npz'
    p.parent.mkdir(exist_ok=True)
    v=velocities(len(z),'HS',eta,role,i,'production',j)
    if p.exists():
        with np.load(p) as f:
            np.testing.assert_array_equal(f['v'],v)
            m=len(f['times'])
            assert m in (3,4)
            np.testing.assert_array_equal(f['times'],times[:m])
            if m==4 or stage=='primary':return p
            old=[f[key] for key in ('u','stats','blocks')]
            saved=[f[key]for key in ('x1','v1','upto','total')]
            cost=float(f['elapsed']);reference=hashlib.sha256(f['u'].tobytes()).hexdigest()
        version=digest(p);a=time.perf_counter()
        added=suffix(x,z,L,v,times,alt,saved)
        u,s,b=(np.concatenate([q,r],axis=0)for q,r in zip(old,added))
        assert reference==hashlib.sha256(u[:3].tobytes()).hexdigest()
        assert version==digest(p)
        atomic(p,v=v,u=u,times=times,stats=s,blocks=b,curve=calc(u,z),elapsed=cost+time.perf_counter()-a,
            primary_seconds=cost,primary_hash=reference,checkpoint_hash=version)
    else:
        assert stage=='primary'
        a=time.perf_counter()
        (u,s,b),(x1,v1,upto,total)=prefix(x,z,L,v,times,alt)
        atomic(p,v=v,u=u,times=times[:3],stats=s,blocks=b,curve=calc(u,z),elapsed=time.perf_counter()-a,
               x1=x1,v1=v1,upto=upto,total=total)
    return p

def check():
    d,x,z,L=setup(.58,'dev',0)
    tests=[]
    for alt,t in [(False,513.4),(True,236.71)]:
        v=velocities(len(z),'horizon-verification',alt)
        times=t*np.array([.01,.1,1.,3.])
        a=time.perf_counter()
        whole=integrate(x,z,L,v,times,alt)
        first,stored=prefix(x,z,L,v,times,alt)
        p=Path('logs/horizon-%d.npz'%alt)
        atomic(p,**dict(zip(['x','v','upto','total'],stored)))
        with np.load(p)as f:stored=[f[k] for k in ['x','v','upto','total']]
        other=suffix(x,z,L,v,times,alt,stored)
        for u,b,h in zip(whole,first,other):np.testing.assert_array_equal(u,np.concatenate([b,h],axis=0))
        r=dict(alternate=alt,t=t,elapsed=time.perf_counter()-a,sha256=hashlib.sha256(whole[0].tobytes()).hexdigest(),
               nblocks=len(whole[2]),bitwise_equal=True)
        tests.append(r);print(now(),r,flush=True)
    asjson(Path('results/horizon.json'),tests)
if __name__=='__main__':
    if sys.platform=='win32':
        import psutil
        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    if sys.argv[1]=='verify':check()
    else:
        assert Path('results/horizon.json').exists()
        role,first,end,workers,method,stage=sys.argv[1:7]
        assert method in ('main','alt')
        assert role in ('dev','val','train','test')
        n=12 if role=='train'else 24
        print(now(),role,first,end,method,stage,'workers',workers,flush=True)
        runlist(launch,[(.58,role,i,j,method=='alt',stage)for i in range(int(first),int(end))for j in range(n)],int(workers))
