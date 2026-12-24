"""Clock diagnostic for fixed-start binary or bounded records (NumPy only).

Each row of records[s] is an independent restart of structure s, not an
individual atom. Columns are fixed probes. Supply a matrix with one row per
prespecified resolution in partitions[s]. Cell labels need not be consecutive.
No floating point confidence claim is based on a rounded log; use the separate
integer check for boundary values. See README and SM for assumptions.
"""
import numpy as np
from pathlib import Path
import argparse,json
BETS=(.25,.50,.90,1.)
def pair_inputs(records,partitions,identifiers=None,seed=620431,temp=50,matchings=32):
    h=np.asarray(records,dtype=np.float64)
    if h.ndim!=3:raise ValueError("shape should be (starts, launches, sites)")
    j,m,k=h.shape
    if min(h.shape)<1 or m%2 or np.any(~np.isfinite(h)) or h.min()<0 or h.max()>1:
        raise ValueError("need an even nonzero number of rows and finite observations in [0,1]")
    bins=np.asarray(partitions)
    if bins.ndim!=3 or bins.shape[0]!=j or bins.shape[2]!=k or bins.shape[1]<1 \
        or not np.issubdtype(bins.dtype,np.integer):
        raise ValueError("use integer labels of shape (starts, resolutions, sites)")
    if not isinstance(matchings,int) or matchings<1:raise ValueError("positive integer matchings")
    ids=list(range(j)) if identifiers is None else [int(i) for i in identifiers]
    if len(set(ids))!=j:raise ValueError("give a different nonnegative ID per start")
    out=[]; summary=[]
    for z in range(j):
        rng=np.random.default_rng([seed,temp,ids[z],2])
        P=np.array([rng.permutation(m) for _ in range(matchings)]).reshape(-1,m//2,2)
        idx=np.arange(m)
        allS=np.square(h[z,:,None,:]-h[z,None,:,:]).sum(-1)/k
        s=allS[P[...,0],P[...,1]]
        Ss=allS[np.triu_indices(m,1)].mean()
        ds=[];stats=[]
        for b in bins[z]:
            cells=np.unique(b,return_inverse=True)[1].reshape(-1)
            Y=np.array([np.bincount(cells,weights=r) for r in h[z]])
            X=Y[:,None,:]-Y[None,:,:]
            D=np.minimum(np.square(X.clip(min=0)).sum(2),np.square(X.clip(max=0)).sum(2))/k
            ds.append([D[P[...,0],P[...,1]],s])
            stats.append([D[np.triu_indices(m,1)].mean(),Ss])
        out.append(ds); summary.append(stats)
    D,S=np.asarray(summary).sum(0).T
    return np.asarray(out),np.divide(D,S,where=S>0,out=np.full_like(D,np.nan))
def _avg(x,axis):
    return np.logaddexp.reduce(x,axis=axis)-np.log(x.shape[axis])
def log_e(stat,u):
    x=np.asarray(stat,float)
    if x.ndim!=5 or x.shape[2]!=2 or x.min()<0. or x[:,:,1].max()>1 or not np.isfinite(x).all():
        raise ValueError("expected nonnegative D/k,S/k with shape (starts,scales,2,matchings,pairs)")
    if u<1:raise ValueError("u must be at least 1")
    a=x[:,:,0]/u-x[:,:,1]
    with np.errstate(divide='ignore'):
        b=np.log1p(a[...,None]*np.asarray(BETS)).sum(axis=3)
    # Average over the fixed matchings within a start. Use the same scale and
    # bet across all starts in a product, then average over the scales and bets.
    return float(_avg(_avg(b,2).sum(0).ravel(),0))
def invert(stat,threshold=380):
    if not 1<threshold<np.inf:raise ValueError("threshold must be finite and larger than one")
    a,b=1.,2.
    base=log_e(stat,a)
    cut=np.log(threshold)
    out=dict(log10_e_at_one=float(base/np.log(10.)),threshold=threshold,certified=False,
             delta_lower=None,residual_net_share_lower=None)
    if base<cut:return out
    while log_e(stat,b)>=cut:b*=2.
    for _ in range(32):
        m=(a+b)/2
        if log_e(stat,m)>=cut:a=m
        else:b=m
    out.update(certified=True,delta_lower=a,residual_net_share_lower=1-1/a)
    return out
def demo():
    # Two deterministic opposite or equal regions, fresh random sign per launch.
    rng=np.random.default_rng(457)
    a=rng.integers(0,2,size=(6,24,1))
    part=np.tile(np.repeat([0,1],32),(6,1,1))
    for other in [a,1-a]:
        h=np.repeat(np.concatenate([a,other],axis=2),32,axis=2)
        raw,d=pair_inputs(h,part)
        res=invert(raw)
        assert (res['certified'] and d[0]==16) if other is not a else (not res['certified'] and d[0]==0)
        print('demo (synthetic)',float(d[0]),res)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--demo',action='store_true')
    ap.add_argument('--input',help='optional local npz containing h, cells and id')
    ap.add_argument('--threshold',default=380,type=float)
    args=ap.parse_args()
    if args.demo:demo()
    if args.input:
        with np.load(args.input,allow_pickle=False) as a:
            x,p=pair_inputs(a['h'],a['cells'],a['id'])
        print('descriptive ratios',p)
        print(json.dumps(invert(x,args.threshold),indent=2))
    elif not args.demo:
        for g in [2,4]:
            with np.load(Path('results/depth')/f'G{g}_stat.npz',allow_pickle=False) as f:
                z=f['obs'][:,0]
            print('G'+str(g),json.dumps(invert(z,args.threshold),indent=2))

