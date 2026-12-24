"""A private-input construction under actual 12-neighbor subtraction. No MD."""
import numpy as np
from pathlib import Path
from scipy.special import betaincc,roots_genlaguerre,gamma
from scipy.stats import poisson
from hard import rng
from measure import pair_stats
from pilot import csvout,write_json
import time

def cdf_cov(rho=.08333333333333333,d=3,quadrature=96):
    # Common Z. ||Y||^2/(1-rho) | Z is noncentral chi-square. Compare to an independent chi-square.
    # Conditional mean of the percentile by a Poisson mixture of central chi-squares.
    assert 0<=rho<1
    f=d/2
    w,h=roots_genlaguerre(quadrature,f-1)
    h=h/gamma(f)
    n=np.arange(150)
    p=poisson.pmf(n[None],w[:,None]*rho/(1-rho))
    a=p@betaincc(f+n,f,1/(2-rho))
    assert abs(h@a-.5)<1.e-12 and abs(h@p.sum(1)-1)<1.e-12
    return float(h@((a-.5)**2))
def maps(u):
    ell,b,n=u.shape
    h=np.empty((ell,b),float)
    for j,a in enumerate(u):
        order=np.argsort(a.ravel(),kind='stable')
        h[j]=np.bincount(order//n,weights=(np.arange(n*b)+.5)/(n*b),minlength=b)
    return h
def example(b,id,ell=24):
    x=rng('filter-example',b,id).normal(size=(ell,b,13,3))
    y=x-x.mean(2,keepdims=True)
    v=np.square(y).sum(-1)  # The factor 13/12 is common to all scores.
    a=maps(v[:,:,:6]);d=maps(v[:,:,6:])
    p,loss,h,ties=pair_stats({0:a,1:d})
    w=2*np.sum(np.square(a+d-(a+d).mean(0)))/(ell-1)
    return dict(cells=b,rep=id,candidates=ell,retrieval=p,loss_per_cell=loss/b,W_per_cell=w/b,frac=loss/w,ties=ties)
def run():
    out=Path('results/measurement');out.mkdir(exist_ok=True)
    c=cdf_cov()
    assert abs(cdf_cov(quadrature=48)-c)<1.e-14 and c>0
    ratio=2*6*7*c/(13/12+13*12*c)
    pred=dict(rho=-1/12,cov=c,loss_per_cell=4*6*7*c,W_per_cell=2*(13/12+13*12*c),fraction=ratio,chance=1/24)
    print('analytic infinite-cell limit',pred,flush=True)
    write_json(out/'limit.json',pred)
    rows=[];means=[]
    t=time.perf_counter()
    for b,n in [(27,64),(216,48),(1728,32),(8000,12),(27000,4)]:
        arr=[example(b,i) for i in range(n)]
        rows.extend(arr)
        mean={k:np.mean([r[k]for r in arr]) for k in ['retrieval','loss_per_cell','W_per_cell','ties']}
        means.append(dict(cells=b,panels=n,**mean,fraction=mean['loss_per_cell']/mean['W_per_cell']))
        print(b,n,'retrieval',round(mean['retrieval'],4),'fraction',round(means[-1]['fraction'],5),'seconds',round(time.perf_counter()-t,2),flush=True)
    csvout(out/'synthetic.csv',rows)
    csvout(out/'synthetic-means.csv',means)
if __name__=='__main__':run()
