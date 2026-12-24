"""Conditional empirical-copula wave diagnostic. Reassign actual vectors by site, never ranks in the objective."""
from waves import *
from scipy.optimize import linear_sum_assignment
def fit(x,L,u,tag,steps=6):
    l,n,d=u.shape
    des=design(x,L,4)
    target=spectrum(u,des)
    mu=u.mean(0);var=np.var(u,axis=0).sum(1)
    n2,midx,num=np.unique(des[0],return_inverse=True,return_counts=True)
    var0=var.mean()*l/(l-1)
    excess=np.maximum(0,target-var0*np.array([1,d-1])/d)
    p=excess*(2/n)
    noise=rng(*tag,'noise').standard_normal(u.shape)*np.sqrt(var[None,:,None]/d)
    orig=np.ascontiguousarray((u-mu).transpose(1,2,0))
    best=np.inf;result=None;trace=[];spectral=[]
    for it in range(steps):
        v=sample_field(des,p[midx],l,(*tag,'field'))+noise
        cost=np.ascontiguousarray(v.transpose(1,0,2))@orig
        order=np.array([linear_sum_assignment(c,maximize=True)[1] for c in cost])
        vec=u[order.T,np.arange(n)]
        sp=spectrum(vec,des)
        err=(np.abs(target-sp).sum(1)@num)/(target.sum(1)@num)
        trace.append(float(err))
        if err<best:
            best=err;result=vec
            spectral=[dict(n2=int(m),long_MD=float(a),trans_MD=float(b),long_surrogate=float(c),trans_surrogate=float(f))for m,(a,b),(c,f) in zip(n2,target,sp)]
        excess_fit=np.maximum(0,sp-var0*np.array([1,d-1])/d)
        update=(excess+.03*var0)/(excess_fit+.03*var0)
        p*=np.clip(update,.25,4.)**.7
    np.testing.assert_array_equal(np.sort((u*u).sum(2),axis=0),np.sort((result*result).sum(2),axis=0))
    return result,trace,spectral
def run(group,t):
    out=outpath(group,t); dest=out/'transport';dest.mkdir(exist_ok=True)
    ids=sorted(int(p.stem)for p in out.glob('*.json') if p.stem.isdigit())
    rows=[];a=time.time()
    for j,i in enumerate(ids):
        p=dest/f'{i}.json'
        if not p.exists():
            x,z,L,u,lag=ka_load(group,t,i)
            c=k.cells_at(x,L,4);G=average_graph(x,L,cutoff=1.64*L/16)
            v,trace,spectral=fit(x,L,u,(group,t,i,'transport4'))
            stats={}
            for view,g in [('raw',None),('cage',G)]:
                stats[view]=summarize(scorevec(v,z,c,g))[0]
            stats['group']=summarize(grouped(x,v,L,c)[0])[0]
            write_json(p,dict(stats=stats,loss=trace,spec=spectral))
        rec=json.loads(p.read_text())
        for name,d in rec['stats'].items():rows.append(dict(id=i,view=name,error=min(rec['loss']),**d))
        if j%8==0:print(group,t,j+1,round(time.time()-a,1),'spectral error',min(rec['loss']),flush=True)
    csvout(dest/'by-start.csv',rows)
    summary=[]
    for view in ['raw','cage','group']:
        s=[r for r in rows if r['view']==view]
        summary.append(dict(view=view,**aggregate(s),spectral_err=float(np.mean([r['error'] for r in s]))))
    csvout(dest/'summary.csv',summary)
    print(group,t,[(r['view'],r['Xi'],r['spectral_err']) for r in summary],flush=True)
if __name__=='__main__':
    for g in sys.argv[1:]:
        for t in (['04685','056'] if g=='G6' else ['044','056']):run(g,t)
