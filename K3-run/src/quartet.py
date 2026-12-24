"""Rank-only residual concurrence in disjoint quartets. See locks/11-disjoint-pairs.md."""
from pathlib import Path
import math,itertools,sys
from functools import lru_cache
from collections import Counter
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import brentq
from scipy.signal import fftconvolve
from scipy.spatial.distance import cdist
from hard import rng
from pilot import csvout,write_json
from release import collect,now
import k3_tools as k
def layouts(x,L,c,packs,key):
    # Absolute centroid coordinates inside the same initial cell.
    a=(x%L)[packs].mean(1);gc=c[packs[:,0]]
    assert len(np.unique(packs))==packs.size and np.all(c[packs]==gc[:,None])
    cell=np.arange(27);order=rng('quartets',*key).permutation(cell)
    pooled=[];within=[];pairs={}
    for b in cell:
        ids=np.flatnonzero(gc==b)
        D=cdist(a[ids],a[ids])
        active=set(range(len(ids)));match=[]
        while len(active)>=2:
            r,s=min(itertools.combinations(sorted(active),2),key=lambda ij:(D[ij],ij))
            match.append((int(ids[r]),int(ids[s])))
            active.difference_update([r,s])
        pairs[b]=match
        if len(ids)<4:continue
        comb=np.array(list(itertools.combinations(ids,2)))
        m=a[comb].mean(1)
        dist=np.linalg.norm(a[comb[:,0]]-a[comb[:,1]],axis=1)
        value=cdist(m,m)-.5*(dist[:,None]+dist[None,:])
        valid=~(comb[:,None,:,None]==comb[None,:,None,:]).any((2,3))
        value[~np.triu(valid,k=1)]=-np.inf
        i,j=np.unravel_index(np.argmax(value),value.shape)
        assert np.isfinite(value[i,j])
        within.append((b,*comb[i],*comb[j]))
    for b,d in zip(order[::2],order[1::2]):
        for far,other in zip(pairs[b],pairs[d]):pooled.append((b,*far,*other))
    for t in (pooled,within):
        y=np.asarray(t,int)
        assert y.ndim==2 and y.shape[1]==5 and len(np.unique(y[:,1:]))==4*len(y)
    return np.asarray(pooled),np.asarray(within)
def comparisons(y,layout):
    a,b,d,e,f=layout.T
    def up(i,j):return (y[:,i]>y[:,j])|((y[:,i]==y[:,j])&(i>j))
    return a,up(b,e),up(d,f)
def counts(y,layout):
    a,x,v=comparisons(y,layout)
    return np.column_stack([a,x.sum(0),v.sum(0),(x&v).sum(0)])
def moment(y,layout):
    a,x,v=comparisons(y,layout)
    i,j=np.triu_indices(len(y),1)
    x=x.astype(float);v=v.astype(float)
    z=.5*((x[i]-x[j])*(v[i]-v[j])).mean(1)
    check=((x*v).sum(0)-x.sum(0)*v.sum(0)/len(y)).mean()/(len(y)-1)
    assert abs(check-z.mean())<1.e-12 and np.max(abs(z))<=.5
    return z
def effect(rows,n=24,alpha=.005):
    data=np.stack(rows)
    idx=k.match_indices(len(data),n)
    def ev(c):return k.log_evalue((data-c)/(.5+c),idx)
    low,hi=0.,.25
    for _ in range(48):
        mid=(low+hi)/2
        if ev(mid)>=-math.log(alpha):low=mid
        else:hi=mid
    return dict(mean_covariance=float(data.mean()),observed_log_e0=ev(0.),lower_positive_covariance=low,
        min_dependent_fraction=4*low,min_mean_TV=low,alpha=alpha)
@lru_cache(1200)
def mass(n,k,m):
    lo=max(0,k+m-n);hi=min(k,m);x=np.arange(lo,hi+1)
    # Exact combinatorial counts. Work in log probabilities for extreme right tails.
    p=np.array([math.comb(k,j)*math.comb(n-k,m-j)/math.comb(n,m)for j in x])
    np.testing.assert_allclose(p.sum(),1.,atol=1.e-14)
    return x,np.log(p)
def combine(a,b):
    if len(a)*len(b)>300000:v=fftconvolve(a,b)
    else:v=np.convolve(a,b)
    assert v.min()>-1.e-12
    v=np.maximum(v,0.)
    return v/v.sum()
def repeat(p,count):
    a=np.ones(1)
    while count:
        if count%2:a=combine(a,p)
        count//=2
        if count:p=combine(p,p)
    return a
def tail(data,n=24):
    a=np.asarray(data,dtype=np.int64).reshape(-1,4)
    k,m,h=a[:,1:].T
    assert np.all(h>=np.maximum(k+m-n,0)) and np.all(h<=np.minimum(k,m))
    obs=int(h.sum());mu=float((k*m).sum()/n)
    var=float((k*(n-k)*m*(n-m)).sum()/(n*n*(n-1)))
    base=dict(strata=len(a),concurrence=obs,expected=mu,variance=var,
              excess=(obs-mu)/(len(a)*n) if len(a) else None)
    frequency=Counter((min(r,s),max(r,s))for r,s in zip(k,m))
    parts=[(*mass(n,int(r),int(s)),int(z)) for (r,s),z in frequency.items()]
    low=sum(int(x[0])*z for x,p,z in parts);top=sum(int(x[-1])*z for x,p,z in parts)
    if obs==low:
        logtail=ub=0.
    elif obs==top:
        logtail=ub=sum(p[-1]*z for x,p,z in parts)
    else:
        def diff(t):
            ans=0.
            for x,p,z in parts:
                logits=p+x*t;w=np.exp(logits-logits.max());ans+=z*((w@x)/w.sum())
            return ans-obs
        # Tilt the conditional sum to the observed threshold, then undo it in the tail.
        t=brentq(diff,0.,100.)if obs>mu else 0.
        pmfs=[];ub=-t*obs
        for x,p,z in parts:
            logits=p+x*t
            logZ=logsumexp(logits)
            if t:ub+=z*logZ
            if len(x)>1:pmfs.append(repeat(np.exp(logits-logZ),z))
        while len(pmfs)>1:
            pmfs.sort(key=len)
            a1=pmfs.pop(0);a2=pmfs.pop(0);pmfs.append(combine(a1,a2))
        g=pmfs[0]
        assert len(g)==top-low+1
        r=g[obs-low:]
        logtail=min(0.,ub+math.log(float(r@np.exp(-t*np.arange(len(r))))))
    assert logtail<=ub+1.e-9
    return dict(**base,log10_p=logtail/np.log(10),p=math.exp(logtail),chernoff_log10=ub/np.log(10))
def results(arr,n=24):
    cross,local=arr
    private=tail(cross,n)
    individual=[dict(cell=j,**tail(local[local[:,0]==j],n))for j in range(27)]
    best=min(individual,key=lambda x:x['log10_p'])
    adj=min(0.,best['log10_p']+math.log10(27))
    return dict(private=private,cell_tests=individual,min_cell=best['cell'],adjusted_log10=adj,
        private_pass=private['p']<.005,one_per_cell_pass=adj<math.log10(.005))
def evaluate(eta,role,first,end):
    tag='HS%d'%round(100*eta)
    if role=='test':
        assert Path('results',tag,'test','decision.json').exists()
        import json
        assert first==0 and end==json.loads(Path('locks/confirmatory.json').read_text())[tag]['n']
    out=Path('results',tag,'quartets',role);out.mkdir(exist_ok=True,parents=True)
    stores={};quartets=[];moments={}
    for i in range(first,end):
        x,z,L,u,t=collect(eta,role,i,24)
        c=k.cells_at(x,L,3);packs=k.groups(x,L,c,10,12)
        layout=layouts(x,L,c,packs,(eta,role,i))
        y=k.filtered_scores(x,u,L,packs)
        # Private per-particle assignment, before projection, matching the pilot code.
        from measure import private
        for arm,v in [('MD',y),('private',k.filtered_scores(x,private(u,tag,role,i,'private'),L,packs))]:
            for a,ls in enumerate(layout):
                result=counts(v,ls)
                stores.setdefault((arm,a),[]).append(result)
                moments.setdefault((arm,a),[]).append(moment(v,ls))
                for (_,g1,g2,g3,g4),(b,r,s,h)in zip(ls,result):
                    quartets.append(dict(id=i,arm=arm,scheme=['across','within'][a],cell=b,g1=g1,g2=g2,g3=g3,g4=g4,X=r,Y=s,both=h))
    csvout(out/'strata.csv',quartets)
    np.savez_compressed(out/'moments.npz',**{f'{a}_{b}':np.array(x) for (a,b),x in moments.items()})
    for arm in ('MD','private'):
        res=results([np.concatenate(stores[arm,a]) for a in [0,1]])
        res['n_starts']=end-first;res['role']=role
        res['secondary']=bool(role=='test' and eta==.58 and arm=='MD')
        for a,name in enumerate(['across_effect','within_effect']):
            res[name]=effect(moments[arm,a])
        write_json(out/(arm+'.json'),res)
        c=res['private']
        print(tag,role,arm,'quartets',c['strata'],'excess',round(c['excess'],5),'log10 tail',round(c['log10_p'],5),'within-cell adjusted log10',round(res['adjusted_log10'],5),flush=True)
def test():
    # Enumerate complete conditional assignments with known margins and ties.
    n=6;spec=[(3,3),(2,4),(1,4)]
    enum=[]
    for successes,m in spec:
        enum.append([sum(v<successes for v in ids) for ids in itertools.combinations(range(n),m)])
    tot=np.array([sum(z)for z in itertools.product(*enum)])
    maxerr=0.
    for pattern in itertools.product(*map(set,enum)):
        t=tail([(0,k,m,h)for (k,m),h in zip(spec,pattern)],n)
        err=abs(t['p']-(tot>=sum(pattern)).mean())
        maxerr=max(maxerr,err)
    assert maxerr<1.e-12
    print('exact small cases',len(tot),'maximum error',maxerr)
    for x in [2501,2710,3000,3800,4980]:
        case=[[0,1,1,int(i<x)] for i in range(5000)]
        est=tail(case,2)
        from scipy.special import gammaln
        r=np.arange(x,5001)
        exact=logsumexp(gammaln(5001)-gammaln(1+r)-gammaln(5001-r)-5000*np.log(2))/np.log(10)
        assert abs(est['log10_p']-exact)<2.e-9
        print('Binomial 5000',x,'log10',est['log10_p'],'error',abs(est['log10_p']-exact))
    # Null with repeated use of the exact same input in different cells.
    # Within-cell contrasts are independent, cross-cell contrasts need not be.
    from release import setup
    _,x,z,L=setup(.55,'dev',0)
    c=k.cells_at(x,L,3);p=k.groups(x,L,c,10,12);gc=c[p[:,0]]
    ls=layouts(x,L,c,p,(.55,'trial',0))
    r=rng('quartet-qa')
    a=r.integers(0,4,(24,len(p)));d=counts(a,ls[0])
    np.testing.assert_array_equal(d,counts(1.8*a+np.arange(24)[:,None],ls[0]))
    print('tie, layout and rank invariance passed')
    arrays=[[],[]]
    for j in range(12):
        q=r.uniform(0,2,(24,len(p)))
        for _,i1,i2,j1,j2 in ls[0]:
            assert gc[i1]==gc[i2] and gc[j1]==gc[j2] and gc[i1]!=gc[j1]
            q[:,j1]=2-q[:,i2]
            q[:,j2]=2-q[:,i1]
        for b in range(2):arrays[b].append(counts(q,ls[b]))
    res=results([np.concatenate(v) for v in arrays])
    assert res['private_pass']
    print('legal one-per-cell example',res['private']['log10_p'],res['adjusted_log10'])
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    else:evaluate(float(sys.argv[1]),sys.argv[2],int(sys.argv[3]),int(sys.argv[4]))
