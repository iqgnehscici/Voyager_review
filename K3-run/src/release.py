"""Delay calibration and NVE releases. Exact elapsed times, independent of any test outcome."""
from prepare import *
def setup(eta,role,num):
    d=hsdir(eta,role,num)
    assert (d/'start.npz').exists(),d
    with np.load(d/'start.npz') as a:
        assert a['elapsed']>=task(eta,role,num)[3]
        return d,a['x'],a['types'],float(a['box'])
def integrate(x,z,L,v,times,alternate=False):
    # Save cumulative unwrapped increments, recentering time and coordinates every 500 units.
    times=np.asarray(times,dtype=float)
    settings=dict(skin=.30,mode=0,factor=39.) if alternate else dict(skin=.36,mode=1,factor=56.)
    elapsed=0.;total=np.zeros_like(x)
    x=x.copy();u=[];diag=[];blocks=[]
    while elapsed<times[-1]:
        end=min(times[-1],elapsed+500.)
        points=times[(times>elapsed)&(times<=end)]
        tt=points if len(points) and points[-1]==end else np.r_[points,end]
        X,V,S=simulate(x,z,L,v,tt-elapsed,**settings)
        dx=X-x
        for w in dx[:len(points)]:u.append(w+total)
        diag.extend(S[:len(points)])
        total+=dx[-1]
        x=X[-1]%L;v=V[-1]
        gap=overlap_check(x,z,L)
        blocks.append(np.r_[end,S[-1],gap])
        elapsed=end
    assert len(u)==len(times)
    u=np.asarray(u)
    assert np.linalg.norm(u.mean(1),axis=-1).max()<1.e-6
    return u,np.asarray(diag),np.asarray(blocks)
def calc(data,z):
    r=np.linalg.norm(data,axis=-1)
    return np.c_[(r<=.30).mean(1), np.sinc(7.8*r[:,z==0]/np.pi).mean(1),r.mean(1),r[:,z==0].mean(1),r[:,z==1].mean(1)]
def calibrate(job):
    eta,role,num,j=job;assert role=='dev'
    d,x,z,L=setup(eta,role,num)
    p=d/f'cal{j}.npz'
    key=('HS',eta,role,num,'calibration',j)
    v=velocities(len(z),*key)
    if p.exists():
        with np.load(p) as f:np.testing.assert_array_equal(v,f['v'])
        return p
    times=np.geomspace(.01,6000 if eta==.58 else 120,101)
    a=time.perf_counter();u,st,blocks=integrate(x,z,L,v,times)
    curve=calc(u,z)
    atomic(p,v=v,times=times,curve=curve,stats=st,blocks=blocks,elapsed=time.perf_counter()-a)
    return p
def crossing(t,y,h):
    w=np.flatnonzero(y<=h)
    if not len(w) or w[0]==0:return None
    j=w[0];return float(np.exp(np.log(t[j-1])+(np.log(t[j])-np.log(t[j-1]))*(y[j-1]-h)/(y[j-1]-y[j])))
def cal_report(eta):
    starts=[];seeds=set()
    for i in range(12):
        q=[]
        for j in range(2):
            d=hsdir(eta,'dev',i)
            with np.load(d/f'cal{j}.npz') as f:
                times=f['times'];q.append(f['curve']);seeds.add(hashlib.sha256(f['v'].tobytes()).hexdigest())
        starts.append(np.mean(q,axis=0))
    assert len(seeds)==24
    avg=np.mean(starts,axis=0)
    t=crossing(times,avg[:,0],.5);tau=crossing(times,avg[:,1],1/np.e)
    loo=[crossing(times,(12*avg[:,0]-q[:,0])/11,.50)for q in starts]
    print(now(),eta,'t*',t,'A scattering time',tau,'LOO',loo,flush=True)
    stem='eta'+str(round(eta*100))
    np.savetxt('results/'+stem+'-calibration.csv',np.c_[times,avg],delimiter=',',header='time,overlap,FsA,mean_length,mean_A,mean_B',comments='')
    assert t and (eta==.58 or (tau and tau*10<=5000))
    record=Path('locks/'+stem+'-lag.json')
    if record.exists():assert json.loads(record.read_text())['tstar']==t
    else:asjson(record,dict(utc=now(),eta=eta,tstar=t,fsA=tau,loo=loo,starts=12,launches=2,seed_sha=sorted(seeds)))
    return t
def getlag(eta):
    return json.loads(Path(f'locks/eta{round(eta*100)}-lag.json').read_text())['tstar']
def production(job):
    eta,role,num,j,alt=job
    if role=='test':
        assert eta==.55 and not alt and j<24
        f=json.loads(Path('locks/confirmatory.json').read_text())
        assert num in f['HS55']['ids'] and getlag(eta)==f['HS55']['lag']
    d,x,z,L=setup(eta,role,num)
    p=d/('alt' if alt else 'nve')/f'{j:02}.npz'
    p.parent.mkdir(exist_ok=True)
    t=getlag(eta)
    times=np.array([.01,.1,1.,3.])*t
    key=('HS',eta,role,num,'production',j)
    v=velocities(len(z),*key)
    if p.exists():
        with np.load(p) as f:
            np.testing.assert_array_equal(v,f['v']);np.testing.assert_array_equal(times,f['times'])
        return p
    a=time.perf_counter()
    u,st,blocks=integrate(x,z,L,v,times,alt)
    atomic(p,v=v,u=u,times=times,stats=st,blocks=blocks,curve=calc(u,z),elapsed=time.perf_counter()-a)
    return p
def collect(eta,role,num,count,alt=False,stage=2):
    d,x,z,L=setup(eta,role,num)
    ys=[]
    for j in range(count):
        with np.load(d/('alt' if alt else 'nve')/f'{j:02}.npz') as f:
            ys.append(f['u'][stage])
    return x,z,L,np.array(ys),getlag(eta)
def runlist(fn,jobs,w):
    failed=[]
    with ThreadPoolExecutor(w) as pool:
        done={pool.submit(fn,j):j for j in jobs}
        for i,f in enumerate(as_completed(done),1):
            try:
                p=f.result()
                if i<=3 or i%8==0 or i==len(jobs):print(now(),i,len(jobs),p,flush=True)
            except Exception as exc:
                import traceback;traceback.print_exception(exc);failed.append((done[f],str(exc)))
    if failed:raise RuntimeError(failed)
if __name__=='__main__':
    if sys.platform=='win32':
        import psutil
        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    eta,role,first,end,w,kind=sys.argv[1:7];eta=float(eta);first=int(first);end=int(end);w=int(w)
    print(now(),eta,role,first,end,w,kind,flush=True)
    if kind=='cal':
        runlist(calibrate,[(eta,role,i,b) for i in range(first,end) for b in range(2)],w)
        if end==12:cal_report(eta)
    else:
        count=int(sys.argv[7]) if len(sys.argv)>7 else (12 if role=='train' else 24)
        assert kind in ['main','alt']
        if role=='test':assert Path('locks/confirmatory.json').exists()
        runlist(production,[(eta,role,i,b,kind=='alt')for i in range(first,end)for b in range(count)],w)
