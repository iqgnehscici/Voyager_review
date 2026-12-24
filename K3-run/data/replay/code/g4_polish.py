"""Continue stalled G4 minimizations. Read all first-pass diagnostics and retain them.
Use position increments and local energy differences, same potential, thresholds and iteration budget.
"""
from g4_run import ct,integer,arr,newvel,Path,Smooth,checkq,rms,minimize,target as first,g4ids
import json,sys
import numpy as np
lib=ct.CDLL(str(next(p for p in (Path('build/libdiff.dylib'),Path('build/libdiff.so')) if p.exists()).resolve()))
lib.energy_anchor.argtypes=[ct.c_int,ct.c_double,integer,arr];lib.energy_anchor.restype=ct.c_void_p
lib.energy_release.argtypes=[ct.c_void_p];lib.energy_release.restype=None
lib.energy_change.argtypes=[ct.c_void_p,arr];lib.energy_change.restype=ct.c_double
where=Path("data/quench");where.mkdir(exist_ok=True)
def target(k,b):
    p=where/first(k,b).name
    return p if p.exists() else first(k,b)
def finish(k,b):
    _,_,ty,L=newvel('050',k,max(0,b))
    with np.load(first(k,b),allow_pickle=False) as a:
        old=json.loads(str(a['diag']))
        if checkq(old):return dict(**old,refined=False)
        copy={z:a[z] for z in a}
        raw=a['raw'];u=a['y'].copy()
    prev=old['iters'];added=0;rc=0;n=len(u)
    s=Smooth(ty,L)
    mxE=0.
    while added+prev<20000 and rc<10:
        state=lib.energy_anchor(n,L,ty,u)
        E0,g=s(u)
        if rc==0:
            z=np.random.default_rng([620433,k,b+1]).normal(size=u.shape)*.0001
            value=lib.energy_change(state,np.ascontiguousarray(z))
            mxE=abs(value-(s(u+z)[0]-E0))
            assert mxE<5.e-8
        scale=1.e-5
        def obj(z):
            d=scale*z.reshape(n,3)
            E,g=s(u+d)
            f=lib.energy_change(state,np.ascontiguousarray(d)) if np.max(np.sum(d*d,1))<.0064 else E-E0
            if rms(g)<=1.e-6:g[:]=0
            return f/scale**2,g.ravel()/scale
        ans=minimize(obj,np.zeros(u.size),method='L-BFGS-B',jac=True,
                       options=dict(gtol=0.,ftol=0.,maxcor=8,maxiter=20000-added-prev,maxls=60,maxfun=40000))
        rc+=1;added+=ans.nit
        lib.energy_release(state)
        u+=scale*ans.x.reshape(u.shape)
        u-=(u-raw).mean(0)
        E,g=s(u)
        if rms(g)<=1.e-6:break
    E,g=s(u)
    s.close()
    d={**old,'rms':rms(g),'mx':abs(g).max(),'U':E/n,'comQ':np.linalg.norm((u-raw).mean(0)),'iters':prev+added,
       'first':old['rms'],'error_local':mxE,'added':added,'reanchor':rc,'refined':True,
       'rms_dx':rms(u-copy['y']),'mx_dx':np.max(np.linalg.norm(u-copy['y'],axis=1))}
    copy.update(diag=json.dumps(d),y=u)
    np.savez(where/first(k,b).name,**copy)
    return d
def main(lim):
    rows=[]
    for k in g4ids:
        for b in range(-1,24):
            if not first(k,b).exists():
                assert lim
                break
            d=finish(k,b);rows.append(d)
        else:continue
        break
    report=dict(n=len(rows),refined=sum(x['refined'] for x in rows),maximum_force_rms=max(x['rms'] for x in rows),
                additional_max=max(x.get('added',0) for x in rows),max_iter=max(x['iters'] for x in rows),
                max_diff=max(x.get('error_local',0.) for x in rows),failed=sum(not checkq(x) for x in rows))
    print(report)
    if not lim:
        Path('results/KA/check_G4.json').write_text(json.dumps(dict(summary=report,entries=rows),indent=1)+'\n')
        assert len(rows)==400 and report['failed']==0
if __name__=='__main__':main(len(sys.argv)>1)

