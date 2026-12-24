"""Grow and equilibrate fixed-size hard-sphere chains. Each checkpoint is independently resumable."""
from hard import *
from concurrent.futures import ThreadPoolExecutor,as_completed
import argparse,datetime
from scipy.special import sph_harm_y
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

def hsdir(eta,role,num):return Path('data/HS')/f'{round(100*eta):02}'/role/f'{num:03}'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def publish(tmp,p):
    # Brief Windows file sharing conflicts should not invalidate a completed block.
    for retry in range(11):
        try:
            tmp.replace(p)
            return
        except PermissionError:
            if retry==10:raise
            time.sleep(min(.5,.01*(2**retry)))
def atomic(p,**obj):
    tmp=p.with_suffix('.tmp')
    with tmp.open('wb') as f:np.savez(f,**obj)
    publish(tmp,p)
def asjson(p,val):
    tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(val,indent=1,allow_nan=False,default=lambda x:x.item()))
    publish(tmp,p)
def structural(x,z,L):
    """Independent periodic geometry, density and compositional modes, and q6 crystallinity."""
    x=np.minimum(x%L,np.nextafter(L,0.))
    k=np.exp(2j*np.pi/L*x)
    sn=(abs(k.sum(0))**2).mean()/len(x)
    f=(z-z.mean())/z.std()
    sc=(abs(f@k)**2).mean()/len(x)
    tree=cKDTree(x,boxsize=L)
    idx=tree.query(x,k=13)[1][:,1:]
    dx=mic(x[idx]-x[:,None],L)
    polar=np.arccos(np.clip(dx[:,:,2]/np.linalg.norm(dx,axis=-1),-1,1))
    az=np.arctan2(dx[:,:,1],dx[:,:,0])
    m=np.arange(-6,7)
    q=sph_harm_y(6,m[None,None,:],polar[:,:,None],az[:,:,None]).mean(1)
    amp=np.linalg.norm(q,axis=-1)
    q/=amp[:,None]
    bond=np.real((q[:,None].conj()*q[idx]).sum(-1))>.70
    strong=bond.sum(-1)>=7
    i,j=np.nonzero(bond&strong[:,None]&strong[idx])
    a=csr_matrix((np.ones(len(i)),(i,idx[i,j])),shape=(len(x),len(x)))
    lbl=connected_components(a,directed=False)[1]
    cluster=np.bincount(lbl[strong]).max(initial=0)
    return dict(Sn=sn,Sc=sc,crystal=strong.mean(),largest=int(cluster),q6=(np.sqrt(4*np.pi/13)*amp).mean(),min_gap=overlap_check(x,z,L))
def prepare(job,location=None):
    eta,role,num,until,block=job
    d=hsdir(eta,role,num) if location is None else Path(location)
    d.mkdir(exist_ok=True,parents=True)
    dest=d/'start.npz';checkpoint=d/'nvt.npz'
    x,z,L=grow(eta,num,d,role)
    source=digest(d/'last.sph')
    identity=(eta,role,num)
    if dest.exists():
        with np.load(dest) as f:
            assert int(f['elapsed'])>=until and str(f['source'])==source
        return d
    assert until%block==0
    if checkpoint.exists():
        with np.load(checkpoint,allow_pickle=False) as f:
            assert int(f['block'])==block and str(f['source'])==source
            x=f['x'];v=f['v'];stats=list(f['stats']);k0=len(stats)
    else:
        v=rng('HS',*identity,'nvt-init').standard_normal(x.shape)
        x%=L;stats=[];k0=0
    started=time.perf_counter()
    for k in range(k0,until//block):
        t0=time.perf_counter()
        t=np.linspace(block/10,block,10)
        key=seed('HS',*identity,'nvt',k)
        X,V,S=simulate(x,z,L,v,t,thermo=key,skin=.36,mode=1,factor=56.)
        dx=X[-1]-x;dx-=dx.mean(0);r=np.linalg.norm(dx,axis=-1)
        x=X[-1]%L;v=V[-1]
        gap=overlap_check(x,z,L)
        temp=S[:,0].mean()
        Z=temp+S[-1,3]/(3*len(z)*block)
        elapsed=time.perf_counter()-t0
        row=[(k+1)*block,temp,Z,S[-1,2],S[-1,5],gap,(r<=.3).mean(),np.sinc(7.8*r[z==0]/np.pi).mean(),elapsed]
        stats.append(row)
        if (k+1)%max(1,until//block//20)==0 or k==0:
            b=d/('block_%06d'%((k+1)*block))
            atomic(b.with_suffix('.npz'),x=x,v=v)
            shape=structural(x,z,L)
            asjson(b.with_suffix('.json'),dict(identity=identity,elapsed=(k+1)*block,**shape))
            print(now(),*identity,'NVT',(k+1)*block,until,'Z',round(Z,4),'xtal',round(shape['crystal'],4),'seconds',round(time.perf_counter()-started,2),flush=True)
        atomic(checkpoint,x=x,v=v,stats=stats,block=block,source=source)
    stats=np.array(stats)
    assert np.isfinite(stats).all()
    step=len(stats)//4
    temp=stats[-5:,1].mean()
    dz=stats[-step:,2].mean()/stats[-2*step:-step,2].mean()-1
    shape=structural(x,z,L)
    flags=[]
    if abs(dz)>.05:flags.append('pressure')
    if abs(temp-1)>.03:flags.append('temperature')
    if shape['crystal']>.05:flags.append('crystal')
    asjson(d/'nvt.json',dict(utc=now(),eta=eta,num=num,role=role,steps=until,block=block,temperature=temp,pressure_shift=dz,**shape,flags=flags,
        stats_columns=['elapsed','T','P_over_density','collisions','max_error_r2','min_gap','overlap','F_A','wall_sec'],growth_sha256=source))
    assert not flags,(identity,flags)
    atomic(dest,x=x,types=z,box=L,eta=eta,elapsed=until,source=source)
    return d
def task(eta,role,num):
    return (eta,role,num,100000 if eta==.58 else 5000,500 if eta==.58 else 50)
def main(args):
    if sys.platform=='win32':
        import psutil
        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    if args.state=='both':
        tasks=[task(e,args.role,i) for i in range(args.first,args.end) for e in [.55,.58]]
    else:tasks=[task(float(args.state),args.role,i) for i in range(args.first,args.end)]
    keys=[seed('HS',e,r,i,'grow')%(2**32-1)+1 for e,r,i,_,_ in tasks]
    assert len(set(keys))==len(keys)
    print(now(),len(tasks),'tasks',args.workers,'workers')
    fails=[]
    with ThreadPoolExecutor(args.workers) as pool:
        futures={pool.submit(prepare,t):t for t in tasks}
        for f in as_completed(futures):
            try: print(now(),'ready',f.result(),flush=True)
            except Exception as ex:
                import traceback;traceback.print_exception(ex);fails.append((futures[f],str(ex)))
    if fails:raise RuntimeError(fails)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for name,kind in [('state',str),('role',str),('first',int),('end',int),('workers',int)]:
        p.add_argument(name,type=kind)
    main(p.parse_args())
