"""Post-lock independent NumPy replay of the supplementary disjoint-comparison results.
With --all, reconstruct group choices and counts from the vector package first.
Otherwise read the stored contingency tables and pair-contrast values.
Run from the package root, using assertions.
"""
import csv, json, itertools, sys, hashlib, math
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from verify_panel import partition, pack, distances, residual
from verify_decisions import matching
names=('across','within')
def num(a,b):np.testing.assert_allclose(a,b,rtol=0,atol=2e-8)
def logprob(data):
    """Direct log-space dynamic programming. No FFT, tail tilt or normal approximation."""
    poly=np.array([0.]);lo=0;obs=0
    for x,y,z in data:
        a=max(0,x+y-24);b=min(x,y);assert a<=z<=b
        logp=[math.log(math.comb(x,k)*math.comb(24-x,y-k)/math.comb(24,y))for k in range(a,b+1)]
        new=np.full(len(poly)+b-a,-np.inf)
        for j,q in enumerate(logp):
            v=new[j:j+len(poly)]
            np.logaddexp(v,poly+q,out=v)
        lo+=a;obs+=z;poly=new
    num(np.logaddexp.reduce(poly),0.)
    return np.logaddexp.reduce(poly[obs-lo:])/math.log(10.)
def from_arms(z,sd):
    # Invert using the four bets in a loop, without taking logs inside one matching.
    n=len(z)
    x=z[np.arange(n)[:,None,None],matching(n,24)]
    def ev(q):
        arr=[]
        for w in [0.25,.5,.9,1.]:
            factors=(.5+q*(1-w)+w*x)/(.5+q)
            with np.errstate(divide='ignore'):
                arr.append(np.sum(np.log(factors.prod(-1).mean(1))))
        return np.logaddexp.reduce(arr)-math.log(4)
    l=0.;h=.25
    for _ in range(48):
        m=(l+h)/2
        if ev(m)<math.log(200):h=m
        else:l=m
    num([sd['mean_covariance'],sd['observed_log_e0'],sd['lower_positive_covariance'],sd['min_dependent_fraction'],sd['min_mean_TV']],
        [z.mean(),ev(0.),l,4*l,l])
def key(t):return int.from_bytes(hashlib.sha256(('231223|'+t).encode()).digest()[:8],'little') or 1
def reconstruct(tag,i,rows,zpair):
    base=Path('results/review')/(tag+'-test')/'all'/f'structure-{i:03}.npz'
    assert hashlib.sha256(base.read_bytes()).hexdigest()==json.loads(base.with_suffix('.json').read_text())['sha256']
    with np.load(base,allow_pickle=False) as f:x,L,u=f['x'],float(f['L']),f['u']
    c=partition(x,3,L);g=pack(x,L,c,distances(x,L))
    centers=x[g].mean(1)
    gc=c[g[:,0]]
    r=np.linalg.norm(centers[:,None]-centers[None],axis=2)
    eta=int(tag[2:])/100
    ordering=np.random.default_rng(key(f'quartets|{eta}|test|{i}')).permutation(27)
    pairs=[];best=[]
    for j in range(27):
        ids=np.where(gc==j)[0].tolist()
        edges=list(itertools.combinations(ids,2))
        chosen=[];used=set()
        for a,b in sorted(edges,key=lambda e:(r[e],e)):
            if a not in used and b not in used:
                chosen.append((a,b));used.update([a,b])
        pairs.append(chosen)
        if len(ids)<4:continue
        def penalized(q):
            (a,b),(d,e)=q
            return (np.linalg.norm(centers[a]+centers[b]-centers[d]-centers[e])-r[a,b]-r[d,e])/2
        v,w=max((q for q in itertools.combinations(edges,2) if len(set(q[0]+q[1]))==4),key=penalized)
        best.append((j,*v,*w))
    across=[(a,*v,*w)for a,b in zip(ordering[::2],ordering[1::2])for v,w in zip(pairs[a],pairs[b])]
    pe=np.random.default_rng(key(f'{tag}|test|{i}|private')).permuted(np.tile(np.arange(24)[:,None],(1,len(x))),axis=0)
    for arm,vel in [('MD',u),('private',u[pe,np.arange(len(x))])]:
        ranks=np.argsort(np.argsort(residual(x,L,g,vel),axis=1,kind='stable'),axis=1)
        for j,q in enumerate([across,best]):
            cell,a,b,d,e=np.array(q).T
            X=(ranks[:,a]>ranks[:,d]).astype(int);Y=(ranks[:,b]>ranks[:,e]).astype(int)
            actual=np.c_[cell,a,b,d,e,X.sum(0),Y.sum(0),(X*Y).sum(0)]
            np.testing.assert_array_equal(np.array(rows[arm,names[j],i]),actual)
            R,S=np.triu_indices(24,1)
            vals=np.mean((X[R]-X[S])*(Y[R]-Y[S]),axis=1)/2
            num(zpair[f'{arm}_{j}'][i],vals)
def review(tag,all_vectors):
    d=Path('results')/tag/'quartets/test'
    rows={}
    with (d/'strata.csv').open(encoding='utf-8')as f:
        for item in csv.DictReader(f):
            k=(item['arm'],item['scheme'],int(item['id']))
            rows.setdefault(k,[]).append(tuple(int(item[t])for t in ('cell','g1','g2','g3','g4','X','Y','both')))
    with np.load(d/'moments.npz',allow_pickle=False)as f:
        pairs={k:f[k]for k in f.files}
    if all_vectors:
        for i in range(80):reconstruct(tag,i,rows,pairs)
        print(tag,'all quartet choices, margins and paired contrasts reproduced',flush=True)
    for arm in ['MD','private']:
        summary=json.loads((d/(arm+'.json')).read_text())
        for j,mode in enumerate(names):
            strata=[rows[arm,mode,s]for s in range(80)]
            for g,v in zip(strata,pairs[f'{arm}_{j}']):
                assert len({a for q in g for a in q[1:5]})==4*len(g)
                avg=np.mean([(z-x*y/24.)/23. for *_,x,y,z in g])
                num(avg,v.mean())
            from_arms(pairs[f'{arm}_{j}'],summary[mode+'_effect'])
            if j==0:
                p=logprob([s[-3:]for t in strata for s in t])
                num(p,summary['private']['log10_p'])
            else:
                vals=[logprob([s[-3:]for t in strata for s in t if s[0]==cell]) for cell in range(27)]
                num(vals,[q['log10_p']for q in summary['cell_tests']])
                adj=min(0.,min(vals)+math.log10(27))
                num(adj,summary['adjusted_log10'])
        print(tag,arm,'log10 tail under privacy',p,'within-cell adjusted log10 tail',adj,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions.')
    for tag in sys.argv[1:]:
        if tag!='--all':review(tag,'--all' in sys.argv[1:])
