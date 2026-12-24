"""Recalculate the numerical decision rules from compact measurements using NumPy only.
Usage: python src/verify_decisions.py results/review/HS58-test results/review/HS55-test
This check starts at pair totals and model means. It cannot certify simulation independence or replace geometry audits.
"""
import math,sys,hashlib,json,csv
from pathlib import Path
import numpy as np

def equal(a,b):
    np.testing.assert_allclose(a,b,atol=2.e-9,rtol=1.e-10)
def matching(n,l):
    # Upper triangle ordinal without the squareform matrix used in the primary analysis.
    gen=np.random.default_rng(231207);ix=[]
    for j in range(n):
        row=[]
        for _ in range(32):
            pq=gen.permutation(l).reshape(-1,2)
            left,right=np.sort(pq,axis=1).T
            row.append(left*(2*l-left-1)//2+right-left-1)
        ix.append(row)
    return np.array(ix)
def verify_bound(data,v,r,alpha):
    w,d,q=(data[v+'_'+s]for s in ('W','D','Q'))
    n=len(w);ell=int(data['ell']);a=max(data[v+'_a1']);B=max(data[v+'_B_D'])
    assert w.shape==(n,ell*(ell-1)//2) and d.max()<=B and d.sum()>0
    cut=(11/9)*a if v=='raw'else 1.
    equal(w.sum()/d.sum(),r['Xi']);equal(1-q.sum()/w.sum(),r['F'])
    equal(cut,r['criterion']);equal(a,r['a1'])
    idx=matching(n,ell)
    z=np.arange(n)[:,None,None]
    left=w[z,idx]/B;right=d[z,idx]/B
    def logev(u):
        inc=left/u-right
        # Direct products within a matching, then average. The bet stays common across all starts.
        bets=np.array([.25,.5,.9,1.])[:,None,None,None]
        factor=1+inc[None]*bets
        assert np.min(factor)>=-1.e-13
        prod=np.prod(np.maximum(0.,factor),axis=-1).mean(axis=-1)
        with np.errstate(divide='ignore'):return np.logaddexp.reduce(np.log(prod).sum(1))-math.log(4.)
    equal(logev(cut),r['log_e'])
    low=0.;high=2*max(data[v+'_M'])
    for _ in range(51):
        u=(low+high)*.5
        if logev(u)>=-math.log(alpha):low=u
        else:high=u
    equal(low,r['lower'])
    assert bool(low>cut)==r['excludes']
    print(f"{v:<7} Xi={w.sum()/d.sum():.6f}  lower={low:.6f}  threshold={cut:.6f}  passed={low>cut}")
    return bool(low>cut)

def bootcounts(n):
    trials=20000
    samples=np.random.default_rng(231208).integers(n,size=(trials,n))
    f=np.zeros((trials,n),float)
    for col in samples.T:f[np.arange(trials),col]+=1
    return np.vstack([np.ones(n),f])
def ci(arr,v,weights,alpha):
    n=len(arr)
    assert arr.min()>0
    mu=weights@arr/n
    point=np.log(mu)@v
    der=np.array(v,dtype=float)/mu
    # Each row weights the contributions of all starts at that replicate's fitted means.
    influence=der@arr.T
    avg=(weights*influence).sum(1)/n
    se=np.sqrt((weights*(influence-avg[:,None])**2).sum(1)/(n*(n-1)))
    if np.any(se<1e-14):return (float(np.exp(point[0])),None,None)
    k1,k2=np.quantile((point[1:]-point[0])/se[1:],[alpha,1.-alpha])
    return np.exp([point[0],point[0]-se[0]*k2,point[0]-se[0]*k1])
def infile(folder,name):
    with (folder/name).open(encoding='utf8') as inp:return list(csv.DictReader(inp))
def verify(path):
    d=Path(path)
    doc=lambda n:json.loads((d/n).read_text())
    record=doc('source.json');limits=doc('limits.json')
    for name,sha in record['files'].items():
        assert hashlib.sha256((d/name).read_bytes()).hexdigest()==sha,(d,name)
    with np.load(d/'measurements.npz',allow_pickle=False)as inp:
        data={s:inp[s]for s in inp.files}
    n=record['starts'];alpha=record['alpha']
    print(d.name,n,'starts',int(data['ell']),'launches')
    assert len(set(data['ids']))==n
    exclusions={r['view']:verify_bound(data,r['view'],r,alpha)for r in limits['limits']}
    if record['role']=='pilot':return
    weights=bootcounts(n)
    components={}
    for row in infile(d,'intervals.csv'):
        arm,view,goal=(row[t]for t in ('arm','view','target'))
        def select(a,q):return data[f'mean_{a}_{view}_{q}']
        if arm in ('E2','E4') and view=='cage' and goal=='MD_over_model_Xi':
            mat=np.column_stack([select(h,k)for h in ['MD',arm]for k in ('W','D')])
            vals=ci(mat,[1,-1,-1,1],weights,alpha)
            ok=vals[1] is not None and vals[1]>1.20
        elif arm=='L'and view in ('raw','cage','transfer')and goal in ('W','D'):
            mat=np.column_stack([select(h,goal)for h in [arm,'MD']])
            vals=ci(mat,[1,-1],weights,alpha)
            eps=.15 if view=='transfer'else .1
            ok=vals[1] is not None and vals[1]>1-eps and vals[2]<1+eps
        else:continue
        for a,b in zip(vals,['ratio','lower','upper']):
            if a is None:assert row[b]==''
            else:equal(a,float(row[b]))
        assert ok==(row['meets_margin']=='True')
        components[arm,view,goal]=ok
        print(f"{arm:<4} {view:<9} {goal:<17} ratio={vals[0]:.6f}  passed={ok}")
    screens=doc('screens.json');margin=infile(d,'marginals.csv')
    for arm in ['P','S','L','E2','E4']:
        rows=[r for r in margin if r['arm']==arm]
        assert len(rows)==2
        ok=True
        for r in rows:
            rel=float(r['split_half'])
            ceiling=math.sqrt(2*max(0,rel)/(1+max(0,rel)))
            equal(ceiling,float(r['ceiling']))
            ok=ok and rel>0 and float(r['correlation'])>=.9*ceiling
            ok=ok and all(abs(float(r[c])-1.)<=.1 for c in ('r10','r50','r90'))
        assert ok==screens[arm]['marginal']
        if arm in ('E2','E4'):ok=ok and abs(screens[arm]['spectrum_ratio']-1)<=.2
        assert ok==screens[arm]['adequate']
    result=doc('decision.json')
    assert all(exclusions[k]==result[k] for k in ('raw','group'))
    assert all(components[v,'cage','MD_over_model_Xi']for v in ['E2','E4'])==result['wave_margin']
    assert all(components['L',v,k] for v in ('raw','cage')for k in ['W','D'])==result['L_totals']
    assert all(screens[v]['adequate'] for v in ['P','S','L'])==result['screen_PSL']
    assert all(screens[v]['adequate'] for v in ['E2','E4'])==result['screen_waves']
    if result['L_transfer'] is not None:
        assert all(components['L','transfer',k] for k in ['W','D'])==result['L_transfer']
    assert result['all_scientific_criteria']==all(result[k] for k in
                   ['raw','group','screen_PSL','screen_waves','wave_margin','L_totals','L_transfer'])
    print('Numerical decisions reproduced. Eligibility and physical interpretations require the study report.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required. Run without -O.')
    assert len(sys.argv)>1
    for p in sys.argv[1:]:verify(p)
