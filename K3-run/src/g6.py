"""Recompute G6 and paired timestep checks from the pinned starts and seeds."""
from pathlib import Path
import ctypes as ct, numpy as np, json, time, hashlib,sys
from concurrent.futures import ThreadPoolExecutor,as_completed
from scipy.spatial import cKDTree
from functools import lru_cache
contract='--uncontracted' not in sys.argv
lib=ct.CDLL(str(Path('env/ka-on.dll' if contract else 'env/ka.dll').resolve()))
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
integer=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
lib.simulate.argtypes=[ct.c_int,arr,arr,integer,ct.c_double,ct.c_double,ct.c_double,ct.c_int,integer,arr,arr,arr]
lib.simulate.restype=ct.c_int
outdir=Path('data/G6/contract-on' if contract else 'data/G6/output')
outdir.mkdir(exist_ok=True,parents=True)
refs=json.loads(Path('data/replay/audit/rank_outputs.json').read_text())
jobs={(r['state'],int(r['id']),r['b'],r['factor']):r for r in refs}
@lru_cache(None)
def initial(t,k):
    with np.load(f'data/G6/T{t}_{k}.npz',allow_pickle=False) as a:
        return np.ascontiguousarray(a['x'],float),np.ascontiguousarray(a['types'],np.int32),float(a['box'][0]),float(a['T'])
def vel(job):
    t,k,b,_=job
    x,z,L,T=initial(t,k)
    rng=np.random.default_rng([621211,int(t),k,b])
    v=rng.standard_normal(x.shape);v-=v.mean(axis=0);v*=np.sqrt((v.size-3)*T/np.sum(v*v))
    vh=hashlib.sha256(v.tobytes()).hexdigest()
    assert vh==jobs[job]['vh'],(job,vh)
    return v,vh
def evolve(x,v,z,L,dt,at):
    X=np.empty((len(at),len(x),3));stats=np.empty((len(at),6));f=np.empty_like(x)
    at=np.array(at,dtype=np.int32)
    code=lib.simulate(len(x),x,v,z,L,dt,.30,len(at),at,X,stats,f)
    assert code==0 and np.isfinite(X).all() and np.isfinite(stats).all()
    return X,stats,f
def preflight():
    for t,k in sorted(set(job[:2] for job in jobs)):
        x,z,L,T=initial(t,k)
        tree=cKDTree(x%L,boxsize=L)
        assert tree.query(x%L,k=2)[0][:,1].min()>.6
        assert np.bincount(tree.query_pairs(1.64*L/16,output_type='ndarray').ravel(),minlength=4096).min()>0
        if k!=19:continue
        v,_=vel((t,k,0,1))
        a=time.perf_counter()
        X,stats,F=evolve(x,v,z,L,.003,[0,1,2,300])
        dt=(time.perf_counter()-a)/300
        f=np.zeros_like(F)
        i,j=tree.query_pairs(2.5,output_type='ndarray').T
        r=x[i]-x[j];r-=L*np.rint(r/L)
        d2=(r*r).sum(1)
        typ=z[i]+z[j]
        sig=np.array([1,.8,.88])[typ];eps=np.array([1,1.5,.5])[typ]
        y=sig**6/d2**3
        vec=(eps*(48*y*y-24*y)/d2*(d2<(2.5*sig)**2))[:,None]*r
        np.add.at(f,i,vec);np.add.at(f,j,-vec)
        err=np.linalg.norm(f-F)/np.linalg.norm(f)
        print('direct force error',t,err,'sec/step',dt,flush=True)
        assert err<1.e-9 and stats[-1,3]<.002
def dest(job):return outdir/('{}_id{:03}_r{:02}_d{}.npz'.format(*job))
def run(job):
    t,k,b,factor=job
    x,z,L,T=initial(t,k)
    v,vh=vel(job)
    p=dest(job)
    if not p.exists():
        at=np.array([10,30,50,100,200,400,550]+([1200,2400,3600,7200,14400,24400] if t=='04685' else []))*factor
        X,stats,_=evolve(x,v,z,L,.003/factor,at)
        d=X[-1]-x;d-=L*np.rint(d/L)
        with p.with_suffix('.tmp').open('wb') as fw:np.savez(fw,disp=d,stats=stats,vh=vh,steps=at)
        p.with_suffix('.tmp').replace(p)
    with np.load(p,allow_pickle=False) as a:
        assert str(a['vh'])==vh and np.isfinite(a['disp']).all()
        stats=a['stats']
        assert a['steps'][-1]==factor*(24400 if t=='04685' else 550)
    digest=hashlib.sha256(p.read_bytes()).hexdigest()
    return dict(job=job,drift=float(stats[-1,3]),com=float(stats[-1,4]),sha256=digest,velocity_sha256=vh,identical=digest==jobs[job]['sha256'])
def main(w):
    preflight()
    if w==0:return
    start=time.time();r=[]
    ordered=sorted(jobs,key=lambda j:(j[0]=='04685',-j[-1],j[1],j[2]))
    with ThreadPoolExecutor(w) as pool:
        future=[pool.submit(run,j) for j in ordered]
        for i,f in enumerate(as_completed(future),1):
            r.append(f.result())
            if i%8==0 or i==1:print(i,round(time.time()-start,1),'exact',sum(u['identical'] for u in r),'drift',max(u['drift'] for u in r),'com',max(u['com'] for u in r),flush=True)
    Path('results/g6-on-reproduction.json' if contract else 'results/g6-reproduction.json').write_text(json.dumps(sorted(r,key=lambda v:v['job']),indent=1))
    assert len(r)==800 and len(set(u['velocity_sha256'] for u in r))==768
    assert max(u['drift'] for u in r)<.002 and max(u['com'] for u in r)<1.e-6
    print('PASS',flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
