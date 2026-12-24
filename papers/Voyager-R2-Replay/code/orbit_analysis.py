"""Offline score and forecast checks for protocol 16, with no simulation or fitting.
The test family uses 192 independent orbits. Mobility is not pooled across sites
as additional replication. Keep diagnostics and predictions on separate tables.
"""
from pathlib import Path
import math,json,csv,itertools,sys
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import brentq
from orbit_power import le
P=Path('results/orbits')
CUTS=(160,720,820)
SHORT=np.array([.0015,.003,.006,.012,.024])
LONG=np.array([.03,.09,.15,.30,.60,.99,1.65,2.4,3.6,5.4,7.2,10.8])
BETS=(.25,.5,.75,.95)
IDS=np.array([a+25*j for a in (1,13) for j in range(16)])
ROWS=[('near',.2,0,1,-1),('far',.2,0,1,-1),('near_far',0,-1,1,1),
    ('far_growth',0,-1,1,1),('late_far',.2,0,1,0),
    ('near_inside_cell',0,-1,1,1),('far_inside_cell',0,-1,1,1),('far_flip',.05,0,1,1)]
def write(name,rows):
    with (P/name).open('w') as f:
        a=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        a.writeheader();a.writerows(rows)
def coarse(x,g):
    p=np.zeros((2048,3))
    np.add.at(p,g,x)
    return p/np.sqrt(np.bincount(g,minlength=2048).clip(min=1))[:,None]
def early():
    with np.load(P/'early.npz',allow_pickle=False) as z:
        time=z['t'];id0=z['id'];c=z['b'];mcount=len(c)
        assert np.array_equal(time,SHORT) and set(id0)==set(IDS)
        assert c.min()>=0 and c.max()<64
        assert np.array_equal(np.unique(id0,return_index=True)[1].argsort(),IDS.argsort().argsort())
        Q=z["alt"];V=z["energy"];VC=z["cenergy"];W=z["area"];J=z['first'];JC=z['cfirst']
        assert Q.shape==(4,5,mcount,3) and W.shape==(2,mcount,3)
        assert V.shape==Q.shape[:-1] and VC.shape==(4,5,2048)
        assert J.shape==(2,mcount) and JC.shape==(2,2048)
    g=c+64*np.repeat(np.arange(32),[np.sum(id0==i) for i in IDS])
    rows=[];res={}
    for idx,(mode,arm) in enumerate(itertools.product(('smooth','sharp'),(1,2))):
        model=idx//2
        for reduced in (False,True):
            tag=mode+str(arm)+('_cell' if reduced else '')
            values=[]
            for k,t in enumerate(time):
                step=.000075/arm; m=round(t/step)
                f=1-1/m**2; u=1-4/m**2
                observed=Q[idx,k];forecast=W[model]*t**6*f*u
                if reduced:observed,forecast=coarse(observed,g),coarse(forecast,g)
                V0=(JC if reduced else J)[model].sum()*t**6*f**2
                V1=(VC if reduced else V)[idx,k].sum()
                n0=np.vdot(forecast,forecast);n1=np.vdot(observed,observed)
                assert n1<=V1*(1+1.e-8)
                err=np.linalg.norm(observed-forecast)/np.sqrt(n0) if n0>0 else np.inf
                cos=np.vdot(observed,forecast)/np.sqrt(n0*n1) if n0*n1>0 else np.nan
                R0=n0/V0 if V0 else np.nan
                R=n1/V1 if V1 else np.nan
                values.append(dict(model=mode,step=step,channel='cells' if reduced else 'sites',m=m,t=t,
                    predicted_sq=n0,observed_sq=n1,relative=err,cosine=cos,
                    V0=V0,V1=V1,R0=R0,R=R,corrected_R=R/u**2))
            rows.extend(values)
            ratio=values[1]['corrected_R']/values[0]['corrected_R']
            er=values[1]['relative'];cs=values[1]['cosine']
            res[tag]=dict(amplitude=bool(er<=.25 and cs>=.97),power=bool(64*.65<=ratio<=64*1.35),
                ratio=ratio,rel=er,cos=cs)
    write('amplitude.csv',rows)
    print('Direct neighbors',mcount)
    return dict(n=int(mcount),rows=res)
def signset():
    x=-np.ones((10,6),np.int64)
    for i,c in enumerate(itertools.combinations(range(1,6),2)):x[i,[0,*c]]=1
    assert np.array_equal(x[0],[1,1,1,-1,-1,-1])
    assert np.allclose(x.T@x/10,1.2*(np.eye(6)-1/6))
    return x
def ratio(a,v):
    assert np.all(v>=0) and np.all(a>=-1e-12) and np.all(a<=v+1.e-12)
    x=np.divide(a,v,out=np.full_like(a,.2,dtype=float),where=v>0)
    assert x.min()>=-1.e-10 and x.max()<=1+1.e-10,(x.min(),x.max())
    return x.clip(0,1)
def summarize(x,q,lo,hi,direction):
    # Equivalence is the minimum over the two one-sided e-values.
    specs=[(.15,1),(.25,-1)] if direction==0 else [(q,direction)]
    mode='equiv' if not direction else ('lower' if direction==1 else 'upper')
    vals=[]
    for u,s in specs:
        assert lo<u<hi and np.all(x>=lo) and np.all(x<=hi)
        fun=lambda a:float(le(x,a,lo,hi,s))
        val=fun(u)
        alt=math.log(math.fsum(math.prod(1+w*((y-u)/(u-lo) if s>0 else (u-y)/(hi-u)) for y in x) for w in BETS)/4)
        assert abs(alt-val)<1.e-9
        inv=[]
        for target in CUTS:
            l=lo+1e-12;h=hi-1e-12
            if fun(l)<math.log(target) and s==1:root=lo
            elif fun(h)<math.log(target) and s==-1:root=hi
            else:root=brentq(lambda a:fun(a)-math.log(target),l,h,xtol=1.e-13)
            inv.append(float(root))
        vals.append(dict(q=u,bound='L' if s>0 else 'U',log10=val/math.log(10),inversion=inv))
    lev=min(r['log10'] for r in vals)
    return dict(mode=mode,parts=vals,log10=lev,passes=[bool(lev>=math.log10(t)) for t in CUTS])
def observed(r,f):
    t1,t2,t3=5,8,11
    N,F=r[:,0],r[:,1]
    return np.column_stack((N[:,0,t1],F[:,0,t1],N[:,0,t1]-F[:,0,t1],
        F[:,0,t2]-F[:,0,t1],F[:,0,t3],N[:,2,t1]-N[:,1,t1],
        F[:,2,t1]-F[:,1,t1],f[:,t3,0]))
def paused(x,row):
    # Label relative location for flags, not an inferential decision.
    name,q,lo,hi,s=row
    if s==0:return int(.15<=x<=.25)
    return int(x>q)-int(x<q)
def boot(x):
    # Shape is draw by start. Use one bootstrap across all columns.
    y=x.reshape(6,32,-1);r=np.random.default_rng([620476])
    sums=[]
    for b in range(100):
        which=r.integers(6,size=(100,6,32))
        sums.append(y[which,np.arange(32)].mean(axis=(1,2)))
    return np.percentile(np.concatenate(sums),[2.5,97.5],axis=0)
def balanced(gram,cells,n):
    s=signset()
    a=s@cells
    ap=((a.clip(min=0))**2).sum(-1)
    an=((a.clip(max=0))**2).sum(-1)
    D=np.minimum(ap,an)/36
    norm=(ap+an)/36
    # h_i is binary. The six-by-six Gram matrix suffices for all ten balanced splits.
    result=np.einsum('oi,ktij,oj->kto',s,gram,s)
    assert result.min()>=0 and result.max()<=9*int(n.max())
    f=result/(9*n[:,None,None])
    assert np.all(f<=1)
    check0=cells.sum(-1)
    assert np.array_equal(check0,np.diagonal(gram,axis1=-1,axis2=-2))
    assert np.array_equal(gram,gram.swapaxes(2,3))
    assert np.array_equal(s[0]@cells[:2,0],cells[:2,0,:3].sum(1)-cells[:2,0,3:].sum(1))
    vv=np.trace(gram,axis1=-1,axis2=-2)/6-gram.sum(axis=(2,3))/36
    assert np.allclose(f.mean(-1),4*vv/(5*n[:,None]))
    m=cells-cells.mean(2,keepdims=True)
    assert np.allclose(norm.mean(-1),(m*m).sum((2,3))/30)
    return f,norm,D
def later():
    with np.load(P/'long.npz',allow_pickle=False) as z:
        ids=z['id'];draw=z['draw'];arm=z['arms'];n=z['n'];t=z['t'];a=z['a'];v=z['v']
        cells=z['far_cells'].astype(np.int64);gram=z['far_gram'].astype(np.int64)
        check=z['check']
    assert a.shape==v.shape==(288,2,3,12)
    assert np.array_equal(t,LONG) and np.allclose(a[:,:,1]+a[:,:,2],a[:,:,0],rtol=0,atol=1e-8)
    assert np.allclose(v[:,:,1]+v[:,:,2],v[:,:,0],rtol=0,atol=1e-8)
    main=arm=='main';pilot=main&(draw==0)
    assert np.array_equal(ids[main].reshape(6,-1),np.tile(IDS,(6,1)))
    assert np.array_equal(draw[main],np.repeat(np.arange(6),32))
    assert set(arm)=={'main','sharp','half','tiny'}
    for k in ('sharp','half','tiny'):
        assert np.array_equal(ids[arm==k],IDS) and not np.any(draw[arm==k])
        assert np.array_equal(n[arm==k],n[pilot])
    r=ratio(a,v)
    f,norm,D=balanced(gram,cells,n[:,1])
    scores=observed(r,f)
    B=boot(scores[main])
    tests=[];report=[]
    for i,row in enumerate(ROWS):
        name,q,lo,hi,s=row
        stats=summarize(scores[main,i],q,lo,hi,s)
        stats.update(name=name,mean=float(scores[main,i].mean()),p025=B[0,i],p975=B[1,i])
        tests.append(stats)
        ref=scores[pilot,i].mean()
        d=dict(name=name,ref32=ref)
        for k,eps in [('half',.03),('sharp',.05),('tiny',None)]:
            val=scores[arm==k,i].mean();dif=val-ref
            d[k]=val;d[k+'_shift']=dif
            if eps is not None:
                d[k+'_flag']=bool(paused(val,row)!=paused(ref,row) or abs(dif)>eps*(hi-lo))
        report.append(d)
    write('paired.csv',report)
    write('scores.csv',[dict(arm=arm[i],id=ids[i],draw=draw[i],**{row[0]:scores[i,k] for k,row in enumerate(ROWS)}) for i in range(len(ids))])
    prof=[];splits=[]; detail=[]
    for label,m in [('main',main),('draw0',pilot),('half',arm=='half'),('sharp',arm=='sharp'),('tiny',arm=='tiny')]:
        for i,sh in enumerate(('near','far')):
            for c,ch in enumerate(('all','cell','inside')):
                for j,t0 in enumerate(t):
                    cur=v[m,i,c,j]
                    prof.append(dict(arm=label,shell=sh,channel=ch,t=t0,mean_R=r[m,i,c,j].mean(),
                        zeros=int((cur==0).sum()),minV=cur.min(),rms=np.sqrt(np.mean(cur/n[m,i])),
                        pAlt=np.sqrt(np.mean(a[m,i,c,j]/n[m,i])),V=cur.mean(),A2=a[m,i,c,j].mean()))
        for j,t0 in enumerate(t):
            for label0,values in [('flip',f),('squares',norm),('opposing',D)]:
                b=values[m,j]
                for l in range(10):
                    detail.append(dict(arm=label,quantity=label0,t=t0,split=l,score=b[:,l].mean()))
                splits.append(dict(arm=label,quantity=label0,t=t0,actual=b[:,0].mean(),scramble=b.mean(),
                    others=b[:,1:].mean(),strict_max=np.mean(b[:,0]>b[:,1:].max(1)),positive=np.mean(b[:,0]>0)))
    write('profiles.csv',prof)
    write('splits.csv',splits)
    write('ten.csv',detail)
    counts=dict(min=n[main].min(0).tolist(),max=n[main].max(0).tolist(),check=check.tolist(),
         zeros={k:int((v[arm==k]==0).sum()) for k in ('main','half','sharp','tiny')},
         nonzero_roundoff_trims=int((np.logical_or(a<0,a>v)).sum()),
         max_split_A=float(np.max(abs(a[:,:,0]-a[:,:,1]-a[:,:,2]))),
         max_split_E=float(np.max(abs(v[:,:,0]-v[:,:,1]-v[:,:,2]))))
    return dict(tests=tests,controls=report,counts=counts,cuts=CUTS)
def test():
    s=signset()
    from itertools import permutations
    xx=np.array([*permutations(range(3))])[[0,3,4,1,2,5]]
    J=np.eye(3)[xx].reshape(6,9)
    assert np.linalg.matrix_rank(J)==5 and np.all(s[0]@J==0)
    rng=np.random.default_rng(158426)
    y=rng.normal(size=(6,10))
    z=np.linalg.lstsq(J,y,rcond=None)[0]
    assert np.max(abs(y-J@z-s[0][:,None]*(s[0]@y)/6))<1e-13
    assert np.isclose(np.linalg.norm(s@y/6)**2/10,np.linalg.norm(y-y.mean(0))**2/30)
    w=rng.integers(0,2,size=(4,12,6,64))
    f,norm,D=balanced(w@w.swapaxes(-1,-2),w,np.full(4,64))
    assert np.allclose(f*64/4,norm)
    for i in range(4):
        for j in range(12):
            for o,a in enumerate(s):
                b=(w[i,j,a==1].sum(0)-w[i,j,a==-1].sum(0))/6
                assert np.isclose(np.mean(b**2)*4,f[i,j,o])
                assert np.isclose(min((b[b<0]**2).sum(),(b[b>0]**2).sum()),D[i,j,o])
    truth=(.16,.16,.04,.04,.20,.04,.04,.15)
    for mu,row in zip(truth,ROWS):
        y=np.full(192,mu)
        a=summarize(y,*row[1:])
        assert a['passes'][0]
    for i in range(6):
        z=summarize(np.full(192,[.22,.22,-.02,-.02,.26,-.03][i]),*ROWS[i][1:])
        assert not z['passes'][0]
    print('Synthetic sign, additive, e-product and binary checks passed.')
def run():
    a=early();z=later()
    (P/'decision.json').write_text(json.dumps(dict(forecasts=a,observations=z),indent=1,
          allow_nan=False)+'\n')
    print('Early check',a)
    for r in z['tests']:
        print(r['name'],'%.6f [%.6f,%.6f], log10(e) %.5f'%(r['mean'],r['p025'],r['p975'],r['log10']),r['passes'])
    print(z['counts'])
if __name__=='__main__':
    if '--test' in sys.argv:test()
    else:run()
