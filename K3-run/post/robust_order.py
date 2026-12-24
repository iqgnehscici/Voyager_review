"""Post-result deterministic stability check for the original group statistic.
No change to test thresholds or formal eligibility. Uses NumPy and the released endpoint vectors.
"""
import math,sys,csv,json,itertools
from pathlib import Path
import numpy as np
from readout import *
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from verify_panel import distances,pack,partition,star,residual
from verify_decisions import matching
MAX_DELTA=.005
PAD=1.e-12
def precompute(score,cells,lam,keep):
    """Scores have shape (launches, groups). The order is by amplitude, then group index."""
    l,n=score.shape
    c=cells
    i,j=np.triu_indices(n,1)
    idx=c[i]!=c[j]
    i=i[idx];j=j[idx]
    diff=score[:,i]-score[:,j]
    ahead=diff>0. # all i < j, so fixed ties go to j
    h=int(c.max())+1
    scores=np.array([np.bincount(c[np.where(z,i,j)],minlength=h)for z in ahead],dtype=np.int32)
    r,s=np.triu_indices(l,1)
    W=((scores[r].astype(float)-scores[s])**2).sum(1)/(n*n)
    packed=np.packbits(ahead,axis=1)
    lookup=np.array([k.bit_count()for k in range(256)],np.uint8)
    D=lookup[packed[r]^packed[s]].sum(1)*lam/n
    a,p=np.nonzero(abs(diff)<=2*keep+PAD)
    price=abs(diff[a,p])
    order=price.argsort()
    a,p=a[order],p[order]
    lower=h*a+c[np.where(ahead[a,p],i[p],j[p])]
    higher=h*a+c[np.where(ahead[a,p],j[p],i[p])]
    return (scores,n,lam,price[order],lower,higher,len(i),W,D)
def envelope(record,delta):
    scores,n,lam,price,lower,higher,edges,W,D=record
    assert 0<=delta<=MAX_DELTA
    l,h=scores.shape
    cnt=np.searchsorted(price,2*delta+PAD,side='right')
    if not cnt:return W,D
    losses=np.bincount(lower[:cnt],minlength=l*h).reshape(l,h)
    gains=np.bincount(higher[:cnt],minlength=l*h).reshape(l,h)
    lo=scores-losses;hi=scores+gains
    r,s=np.triu_indices(l,1)
    # Every possible difference is in [lo_r-hi_s, hi_r-lo_s] in that component.
    dist=np.maximum(0,np.maximum(lo[r]-hi[s],lo[s]-hi[r]))
    Wmin=(dist.astype(float)**2).sum(1)/(n*n)
    changes=losses.sum(1)
    Dmax=np.minimum(edges*lam/n,D+lam/n*(changes[r]+changes[s]))
    assert np.all(Wmin<=W+1.e-10)and np.all(Dmax>=D-1.e-10)
    return Wmin,Dmax
def small():
    rng=np.random.default_rng(231244)
    # Exhaust all linear extensions for 6 groups, 3 cells, two releases, for each example.
    c=np.repeat(np.arange(3),2);lam=star(np.bincount(c));n=len(c)
    i,j=np.triu_indices(n,1);i,j=i[c[i]!=c[j]],j[c[i]!=c[j]]
    orders=np.asarray(list(itertools.permutations(range(n))))
    edge=(orders[:,i]>orders[:,j]).astype(int)
    v=(np.eye(3)[c[i]]-np.eye(3)[c[j]])/n
    maps=edge@v
    checks=0
    for trial in range(24):
        score=np.round(rng.uniform(0,.025,(2,n)),3)
        record=precompute(score,c,lam,MAX_DELTA)
        for delta in [0.,.0001,.001,.002,.005]:
            def admissible(x):
                forced=x[:,None]-x[None,:]>2*delta+PAD
                return np.where(np.all((orders[:,:,None]>orders[:,None,:])|~forced,axis=(1,2)))[0]
            aa,bb=map(admissible,score)
            assert len(aa)>0 and len(bb)>0
            d=lam*(np.abs(edge[aa,None,:]-edge[bb])).sum(-1)/n
            w=((maps[aa,None,:]-maps[bb])**2).sum(-1)
            lo,hi=envelope(record,delta)
            assert lo[0]<=w.min()+1.e-12 and hi[0]>=d.max()-1.e-12
            checks+=len(aa)*len(bb)
    print(checks,'small paired total orders satisfy both bounds.',flush=True)
    return checks
def prepare(tag,i):
    path=R/'review'/(tag+'-test')/f'all/structure-{i:03}.npz'
    with np.load(path,allow_pickle=False)as f:
        x,L,u=f['x'],float(f['L']),f['u']
        c=partition(x,3,L)
        g=pack(x,L,c,distances(x,L))
        cells=c[g[:,0]]
        y=np.sqrt(residual(x,L,g,u))
        lam=star(np.bincount(cells))
        record=precompute(y,cells,lam,MAX_DELTA)
        np.testing.assert_allclose(record[-2],f['group_W'],atol=1.e-9,rtol=1.e-10)
        np.testing.assert_allclose(record[-1],f['group_D'],atol=1.e-9,rtol=1.e-10)
        return record,np.median(y)
def calculate(tag,checks):
    out=R/'sensitivity'/tag
    out.mkdir(exist_ok=True,parents=True)
    pa,median=zip(*(prepare(tag,i)for i in range(80)))
    B=doc(folder(tag)/'upper.json')['group']['B']
    sel=matching(len(pa),24)
    def evaluate(delta):
        w,d=np.stack([envelope(a,delta)for a in pa],axis=1)
        assert d.max()<=B
        z=((w-d)/B)[np.arange(len(pa))[:,None,None],sel]
        log=[]
        for b in (.25,.5,.9,1.):
            with np.errstate(divide='ignore'):
                log.append(np.log((1+b*z).prod(-1).mean(1)).sum())
        return dict(delta=delta,W_floor=w.mean(),D_ceiling=d.mean(),
                    log_e_floor=np.logaddexp.reduce(log)-np.log(4.))
    grid=[evaluate(x)for x in (0.,1e-7,1e-6,1e-5,2e-5,5e-5,.0001,.0002,.0005,.001,.002,.005)]
    assert np.all(np.diff([q['log_e_floor']for q in grid])<=1e-10)
    np.testing.assert_allclose(grid[0]['log_e_floor'],limit(tag,'group')['log_e'],rtol=0,atol=1.e-8)
    np.testing.assert_allclose(grid[0]['W_floor'],point(tag,'MD','group','W'),atol=1.e-9)
    np.testing.assert_allclose(grid[0]['D_ceiling'],point(tag,'MD','group','D'),atol=1.e-9)
    threshold=math.log(100.)
    result=dict(protocol='Post-result deterministic sensitivity only',state=tag,check_total=checks,
            padding=PAD,reference_log_e=grid[0]['log_e_floor'],log_threshold=threshold,mean_median_score_root=np.mean(median))
    if grid[0]['log_e_floor']>=threshold:
        lo=0.;hi=MAX_DELTA
        assert grid[-1]['log_e_floor']<threshold
        for _ in range(28):
            mid=(lo+hi)/2
            if evaluate(mid)['log_e_floor']>=threshold:lo=mid
            else:hi=mid
        x,y=evaluate(lo),evaluate(hi)
        assert x['log_e_floor']>=threshold>y['log_e_floor']
        result.update(sufficient_delta=lo,first_unresolved=hi,log_e_floor=x['log_e_floor'],
                per_particle_bound=3*lo/np.sqrt(10),relative_to_mean_median=lo/np.mean(median))
    else:result['sufficient_delta']=None
    with (out/'envelope.csv').open('w',encoding='utf-8',newline='')as fp:
        w=csv.DictWriter(fp,fieldnames=list(grid[0]));w.writeheader();w.writerows(grid)
    (out/'stability.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(result,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    n=small()
    for t in sys.argv[1:]or den:calculate(t,n)
