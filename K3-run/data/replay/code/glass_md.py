"""Validate and run G2. See 06_glass. Jobs are independent, restartable and have deterministic seeds."""
from pathlib import Path
import os,ctypes as ct,hashlib,sys,json,time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from glass_inputs import cases
from glass_io import check
dest=Path("data/G2");dest.mkdir(exist_ok=True,parents=True)
flags=Path("results/KA");flags.mkdir(exist_ok=True,parents=True)
steps=[10,30,50,100,200,400,550,1200,2400,3600,7200,14400,24400]
nend={'050':3600,'056':550,'04685':24400}
temps=list(nend)
dll=next(p for p in (Path('build/libka.dylib'),Path('build/libka.so')) if p.is_file())
lib=ct.CDLL(str(dll.resolve()))
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
integer=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
lib.simulate.argtypes=[ct.c_int,arr,arr,integer,ct.c_double,ct.c_double,ct.c_double,ct.c_int,integer,arr,arr,arr]
lib.simulate.restype=ct.c_int
def start(T,k):
    with np.load(f'data/starts/T{T}_{k}.npz',allow_pickle=False) as a:
        return np.ascontiguousarray(a['x'],float),np.ascontiguousarray(a['types'],np.int32),float(a['box'][0]),float(a['T'])
def newvel(T,k,b):
    x,i,L,theta=start(T,k)
    check(abs(theta-float("0."+T[1:]))<1.e-9)
    rng=np.random.default_rng([620426,int(T),k,b])
    v=rng.standard_normal(x.shape);v-=v.mean(axis=0);v*=np.sqrt((v.size-3)*theta/np.sum(v*v))
    return x,v,i,L
def evolve(x,v,i,L,dt,at,skin=.30):
    n=len(x);X=np.empty((len(at),n,3));stats=np.empty((len(at),6))
    f=np.empty_like(x)
    at=np.asarray(at,np.int32)
    status=lib.simulate(n,np.ascontiguousarray(x),np.ascontiguousarray(v),i,L,dt,skin,len(at),at,X,stats,f)
    check(status==0 and np.isfinite(X).all() and np.isfinite(stats).all())
    return X,stats,f
def direct(x,typ,L):
    sig=np.array([1.,.8,.88])
    eps=np.array([1.,1.5,.5])
    F=np.zeros_like(x);V=0.
    # Every ordered pair, independently of the C++ list and arithmetic.
    for j in range(0,len(x),40):
        d=x[j:j+40,None,:]-x[None,:,:];d-=L*np.rint(d/L)
        d2=np.einsum('ijk,ijk->ij',d,d)
        kind=typ[j:j+40,None]+typ[None,:]
        u,v=np.where((d2>0)&(d2<(2.5*sig[kind])**2))
        kind=kind[u,v];s,e=sig[kind],eps[kind]
        r2=d2[u,v];z=s**6/r2**3
        V+=np.sum(2*e*(z*z-z-.4**12+.4**6))
        coeff=e/r2*(48*z*z-24*z)
        np.add.at(F,j+u,coeff[:,None]*d[u,v])
    return F,V
def validate():
    checks=[]
    for T in temps:
        x,v,i,L=newvel(T,1,0)
        t=time.monotonic()
        grid=[0,1,2,3,25,300]
        X,rows,f=evolve(x,v,i,L,.003,grid)
        print('runtime',T,(time.monotonic()-t)/300,flush=True)
        for j in [0,2,5]:
            y=X[j];g,U=direct(y,i,L)
            f1=evolve(y,v,i,L,.003,[0])[2]
            # At step 2 also test actual list reuse via the Verlet position recurrence.
            fd=f1 if j!=2 else (X[3]-2*X[2]+X[1])/.003**2
            rec=np.linalg.norm(g-fd)/np.linalg.norm(g)
            rms=np.linalg.norm(g-f1)/np.linalg.norm(g)
            dv=abs(U/len(x)-rows[j,0])
            print('reference',T,grid[j],rms,dv,rec,rows[j,3:5],flush=True)
            checks.append(dict(T=T,step=grid[j],rms=rms,recurrence=rec,energy_disagreement=dv,drift=rows[j,3],com=rows[j,4]))
            assert rms<1.e-9 and rec<1.e-9 and dv<1.e-9 and rows[j,3]<.002 and rows[j,4]<1.e-6
        X2,_,_=evolve(x,v,i,L,.003,grid,.22)
        assert np.max(abs(X2[:5]-X[:5]))<1.e-8
    Path('checks/KA_forces.json').write_text(json.dumps(checks,indent=2)+'\n')
def path(case):
    T,k,b,factor=case
    return dest/f'run_T{T}_{k:03}_{b:02}_d{factor}.npz'
def jobs(T):
    for k in cases(T,2):
        for b in range(24):yield (T,k,b,1)
        if T=='050' and k in (1,26):
            for b in range(8):yield (T,k,b,2)
def single(case):
    T,k,b,factor=case
    dest1=path(case)
    if not dest1.exists():
        x,v,i,L=newvel(T,k,b)
        grid=np.array([z for z in steps if z<=nend[T]])
        X,rows,f=evolve(x,v,i,L,.003/factor,grid*factor)
        vh=hashlib.sha256(v.tobytes()).hexdigest()
        tmp=dest1.with_suffix('.part')
        with tmp.open('wb') as stream:
            np.savez(stream,X=X,stats=rows,step=grid,vhash=vh)
        tmp.rename(dest1)
    with np.load(dest1,allow_pickle=False) as a:
        s=a['stats'];assert np.isfinite(a['X']).all() and a['step'][-1]==nend[T]
        vh=str(a['vhash'])
    return dict(T=T,id=k,b=b,dtfactor=factor,vhash=vh,drift=s[-1,3],com=s[-1,4],lists=s[-1,5])
def main(procs,Tlist):
    assert Path('checks/KA_forces.json').is_file()
    for T in Tlist:
        jobs1=list(jobs(T));t=time.monotonic()
        print('Start',T,len(jobs1),time.asctime())
        rows=[]
        with ProcessPoolExecutor(max_workers=procs) as p:
            for i,o in enumerate(p.map(single,jobs1)):
                rows.append(o)
                if i%6==0 or i==len(jobs1)-1:
                    print(T,i+1,len(jobs1),round(time.monotonic()-t,1),'s, max drift',max(r["drift"] for r in rows), 'COM',max(r['com'] for r in rows),flush=True)
        (flags/f'run_T{T}.json').write_text(json.dumps(rows,indent=1)+'\n')
        assert len(set(a['vhash'] for a in rows))==sum(a['dtfactor']==1 for a in rows)
        assert max(r['drift'] for r in rows)<.002 and max(r['com'] for r in rows)<1.e-6
if __name__=='__main__':
    if len(sys.argv)==1 or sys.argv[1]=='validate':validate()
    else:main(int(sys.argv[1]),sys.argv[2:] or temps)

