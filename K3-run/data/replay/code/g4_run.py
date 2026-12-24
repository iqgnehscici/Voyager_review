"""Fresh G4 control experiment. All starts and algorithms fixed in protocol 08."""
import sys,json,ctypes as ct,hashlib,time,os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from glass_md import newvel,evolve,arr,integer
from glass_io import check,np
from g4_fetch import g4ids
from scipy.optimize import minimize
dest=Path('data/G4');dest.mkdir(exist_ok=True)
lib=ct.CDLL(str(next(p for p in (Path('build/libquench.dylib'),Path('build/libquench.so')) if p.exists()).resolve()))
lib.smooth_new.argtypes=[ct.c_int,ct.c_double,integer,ct.c_double]
lib.smooth_new.restype=ct.c_void_p
lib.smooth_free.argtypes=[ct.c_void_p];lib.smooth_free.restype=None
lib.smooth_force.argtypes=[ct.c_void_p,arr,arr];lib.smooth_force.restype=ct.c_double
class Smooth:
    def __init__(self,ty,L):
        self.ty=ty
        self.state=lib.smooth_new(len(ty),L,ty,.20)
        assert self.state
    def __call__(self,x):
        out=np.zeros_like(x)
        e=lib.smooth_force(self.state,np.ascontiguousarray(x),out)
        return e,-out
    def close(self):
        lib.smooth_free(self.state)
def rms(x):return np.linalg.norm(x)/np.sqrt(x.size)
def quench(x,ty,L):
    s=Smooth(ty,L)
    u=x.ravel().copy()
    V0,g=s(u);iters=0;calls=1;restarts=0
    while rms(g)>1.e-6 and iters<20000 and restarts<80:
        def obj(y):
            E,g=s(y)
            r=rms(g)
            if r<=1.e-6:return E,np.zeros_like(g)
            return E,g
        ans=minimize(obj,u,method='L-BFGS-B',jac=True,options=dict(gtol=0.,ftol=0.,maxcor=8,maxiter=20000-iters,maxls=80,maxfun=40000))
        iters+=ans.nit
        calls+=ans.nfev;restarts+=1
        u=ans.x.copy()
        u-=np.tile((u.reshape(-1,3)-x).mean(0),len(ty))
        V,g=s(u);calls+=1
    v=u.reshape(x.shape)
    V,g=s(v)
    s.close()
    err=np.linalg.norm((v-x).mean(0))
    diag=dict(rms=float(rms(g)),mx=float(abs(g).max()),iters=int(iters),calls=int(calls),restarts=restarts-1,
              U0=V0/len(ty),U=V/len(ty),comQ=float(err))
    return v,diag
def checkq(d):
    return d['rms']<=1.e-6 and d['U']<=d['U0'] and d['comQ']<1.e-6 and d['iters']<=20000
def validate():
    # Separate, unheld start. Double sum over pairs. Analytic patch evaluated by another route.
    x,v,i,L=newvel('050',1,1)
    m=Smooth(i,L)
    E,g=m(x)
    U=0.;F=np.zeros_like(x)
    for z in range(0,len(i),64):
        d=x[z:z+64,None,:]-x[None,:,:];d-=L*np.rint(d/L)
        r=np.linalg.norm(d,axis=-1)
        t=i[z:z+64,None]+i[None,:]
        a,b=np.where((r>0)&(r<2.5*np.array([1.,.8,.88])[t]))
        s=np.array([1.,.8,.88])[t[a,b]];e=np.array([1.,1.5,.5])[t[a,b]]
        r=r[a,b];q=r/s;u=np.minimum(1.,(2.5-q)/.02)
        w=3*u*u-2*u**3
        phi=4*e*(q**-12-q**-6+2.5**-6-2.5**-12)
        dr=4*e*(-12*q**-13+6*q**-7)/s
        U+=.5*sum(w*phi)
        np.add.at(F,z+a,((w*dr-phi*6*u*(1-u)/(.02*s))/r)[:,None]*d[a,b])
    de=abs(E-U)/len(i);df=rms(g-F)/rms(g)
    e=1.e-6
    ds=abs((m(x+e*v)[0]-m(x-e*v)[0])/(2*e)-np.sum(v*g))/max(1.,abs(np.sum(v*g)))
    m.close()
    check(de<1e-9 and df<1e-9 and ds<1e-5)
    t=time.monotonic()
    y,res=quench(x,i,L)
    rep=dict(energy=de,force=df,directional=ds,minimizer=res)
    print(json.dumps(rep,indent=2),'seconds',time.monotonic()-t)
    check(checkq(res))
    Path('checks/KA4_solver.json').write_text(json.dumps(rep,indent=2)+'\n')
def target(k,b):return dest/f'T050_{k:03}_{b+1:02}.npz'
def run(item):
    k,b=item
    f=target(k,b)
    if f.exists():
        with np.load(f,allow_pickle=False) as a:return json.loads(str(a['diag']))
    x,v,i,L=newvel('050',k,max(b,0))
    assert x.shape==(4096,3) and i.shape==(4096,) and v.shape==x.shape
    extra={}
    if b>=0:
        X,stats,_=evolve(x,v,i,L,.003,np.arange(3500,3701,5))
        x=X[20];extra.update(average=X.mean(0),stats=stats)
        assert np.all(np.isfinite(X)) and stats[-1,3]<.002 and stats[-1,4]<1.e-6
    y,diag=quench(x,i,L)
    diag.update(ID=k,b=b)
    if b>=0:diag.update(hash_v=hashlib.sha256(v.tobytes()).hexdigest(),drift=stats[-1,3],com=stats[-1,4])
    assert np.isfinite(y).all()
    tmp=f.with_suffix('.part')
    with tmp.open('wb') as z:np.savez(z,raw=x,y=y,diag=json.dumps(diag),**extra)
    tmp.replace(f)
    return diag
def main(p):
    rows=[]
    assert Path('checks/KA4_solver.json').exists() and Path('protocol/08_g4.md.sha256').exists()
    jobs=[(k,b) for k in g4ids for b in range(-1,24)]
    t=time.monotonic()
    with ProcessPoolExecutor(max_workers=p) as ex:
        for u in ex.map(run,jobs):
            rows.append(u)
            if len(rows)%10==0:
                print(len(rows),len(jobs),round(time.monotonic()-t,1),'max rms',max(r['rms'] for r in rows),
                      'failed',sum(not checkq(r) for r in rows),flush=True)
    assert len({r['hash_v'] for r in rows if r['b']>=0})==384
    Path('results/KA/run_G4.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='check':validate()
    else:main(int(sys.argv[1]))

