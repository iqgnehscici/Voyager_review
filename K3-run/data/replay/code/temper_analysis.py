"""Protocol 17. Read only G5 compressed indicators and starting cell assignments.
All five comparisons, including both directions of Q, use integer arithmetic.
"""
from pathlib import Path
from decimal import Decimal, localcontext
import sys,math,json,csv,functools
import numpy as np
from regional_returns import pair_inputs,log_e
BASE=Path('results/replication')
K=4096
TARGETS=(100,660,820)
A=(5,10,18,20)
B=(5,10,15,19)
def read(T):
    with np.load(BASE/f'T{T}.npz',allow_pickle=False) as z:
        ids=z['id'];cells=z['cells']
        H=np.unpackbits(z['h'],axis=-1);half=np.unpackbits(z['half'],axis=-1)
    assert H.shape==(16,24,K) and half.shape==(2,8,K)
    assert np.array_equal(ids,np.arange(16)*25+7)
    assert cells.shape==(16,K) and cells.max()<64
    return ids,cells,H,half
def each(h,q):
    m=len(h);i,j=np.triu_indices(m,k=1)
    Y=np.array([np.bincount(q[r.astype(bool)],minlength=64) for r in h],dtype=np.int64)
    R=np.sum(h,axis=1,dtype=np.int64)
    assert np.array_equal(R,Y.sum(1))
    x=Y[:,None]-Y[None,:]
    D=np.minimum(np.square(x.clip(min=0)).sum(-1),np.square(x.clip(max=0)).sum(-1))
    S=(h[:,None,:]!=h[None,:,:]).sum(-1)
    U=np.minimum(D,K)
    calc=dict(Q=R.mean()/K,meanD=D[i,j].mean(),meanU=U[i,j].mean(),meanS=S[i,j].mean(),
              p=(D[i,j]>S[i,j]).mean(),cap=(D[i,j]>K).mean(),chi=R.var(ddof=1)/K,
              I=h.var(axis=0,ddof=1).mean(),vc=Y.var(axis=0,ddof=1).sum()/K)
    assert abs(calc['I']-calc['meanS']/(2*K))<1.e-12
    return D,S,R,calc
def overview(ts):
    r={j:np.mean([a[j] for a in ts]) for j in ts[0]}
    r.update(delta=r['meanD']/r['meanS'] if r['meanS'] else None,
             capped=r['meanU']/r['meanS'] if r['meanS'] else None)
    return r
def collect(T,H,half,ids,cells):
    dat=[];rows=[];a=[];b=[]
    for i,k in enumerate(ids):
        D,S,R,calc=each(H[i],cells[i])
        rng=np.random.default_rng([620431,int(T),int(k),2])
        p=np.array([rng.permutation(24).reshape(12,2) for _ in range(32)])
        u,v=p.transpose((2,0,1))
        dat.append((D[u,v],S[u,v],R));rows.append(calc)
        if i<2:
            a.append(each(H[i,:8],cells[i])[-1]);b.append(each(half[i],cells[i])[-1])
    D,S,R=[np.asarray(x) for x in zip(*dat)]
    assert D.shape==S.shape==(16,32,12) and R.shape==(16,24)
    chk,ratio=pair_inputs(H,cells[:,None],ids,temp=int(T))
    assert np.array_equal(chk[:,0,0]*K,D) and np.array_equal(chk[:,0,1]*K,S)
    pool=overview(rows)
    if pool['delta'] is not None:assert abs(float(ratio[0])-pool['delta'])<1.e-11
    extra=dict(primary=pool,step8=overview(a),half8=overview(b),half_by_id=b,step_by_id=a)
    table=[dict(T=T,id=int(k),**r) for k,r in zip(ids,rows)]
    return (D,S,R),extra,table
def num(logs):
    p=np.array(logs)
    return np.logaddexp.reduce(p,axis=-1)-np.log(p.shape[-1])
def score(values,scale,bets):
    # Either (start,matching,pair) or a single independent flat list.
    raw=np.asarray(values)
    assert raw.ndim in [1,3] and raw.dtype==np.int64 and raw.min()>=-scale
    f=20*scale
    vals=raw.tolist()
    if raw.ndim==3:
        j,m,r=raw.shape
        den=(m*f**r)**j*len(bets)
        n=sum(math.prod(sum(math.prod(f+w*x for x in pair) for pair in start) for start in vals) for w in bets)
    else:
        den=f**len(vals)*len(bets)
        n=sum(math.prod(f+w*x for x in vals) for w in bets)
    # Independent floating-point log score check.
    with np.errstate(divide='ignore'):
        a=np.log1p(np.asarray(bets)[:,None]*raw[...,None,:]/f).sum(-1)
    approx=num(num(a.swapaxes(-1,-2)).sum(0) if raw.ndim==3 else a)
    if n:
        assert abs(approx-(math.log(n)-math.log(den)))<1.e-10
    else:assert approx==-np.inf
    return n,den
def fmt(n,d):
    with localcontext() as ctx:
        ctx.prec=22
        return str(Decimal(n)/Decimal(d))
def detail(nd):
    n,d=nd
    return dict(value=fmt(n,d),log10=None if n==0 else (math.log(n)-math.log(d))/math.log(10),
                passes=[n>=t*d for t in TARGETS])
def calc(a,b):
    D,S,R=a;D1,S1,R1=b
    U=np.minimum(D,K);V=np.minimum(D1,K)
    q0=[score((K+s*10*(R-R1)).ravel(),9*K,B) for s in [1,-1]]
    assert q0[0][1]==q0[1][1]
    p0=score(20*((D>S).astype('int64')-(D1>S1).astype('int64'))-3,23,B)
    vals=[score(3*X-4*S,4*K,A) for X in (D,U)]
    chk=np.stack([D,S],axis=1)[:,None]/K
    assert abs(log_e(chk,4/3)-detail(vals[0])['log10']*math.log(10))<1.e-10
    vals.extend([score(11*S1-10*V,10*K,A),p0,min(q0)])
    return ([detail(v) for v in vals],[detail(z) for z in q0])
def invert(D,S):
    # Threshold root bracket, mesh 1.e-6. Endpoints checked by integer arithmetic.
    den=1000000
    @functools.lru_cache(None)
    def value(n):
        return score(den*D-n*S,n*K,A)
    out={}
    for t in TARGETS:
        lo,hi=den,2*den
        if value(lo)[0]<t*value(lo)[1]:
            out[str(t)]=dict(certified=False)
            continue
        while value(hi)[0]>=t*value(hi)[1]:
            lo,hi=hi,hi*2
            assert hi<=K*den*2
        while hi>lo+1:
            m=(lo+hi)//2
            if value(m)[0]>=t*value(m)[1]:lo=m
            else:hi=m
        assert value(lo)[0]>=t*value(lo)[1] and value(hi)[0]<t*value(hi)[1]
        out[str(t)]=dict(certified=True,delta_low=lo/den,delta_high=hi/den,
                         e_low=fmt(*value(lo)),e_high=fmt(*value(hi)),share_low=fmt(lo-den,lo))
    return out
def fixed_group():
    # Illustrative bound for two strengths on a fixed group graph, no molecular observations.
    from fractions import Fraction as F
    w=F(1,100)
    var=8*(4+60*w)
    fourth=64*var+3*var**2
    upper=1024*(1+15*w*w)/248**2+64*fourth/(3600-64*var)**2
    v=64*F(5,4)*512**2
    lower=1-2*v/(v+(16384-4096)**2)
    assert lower-upper>F(3,20) and 2*lower>F(4,3)
    return dict(warm_p_upper=float(upper),warm_delta_upper=float(64*var/4096),
                cold_p_lower=float(lower),cold_capped_lower=float(2*lower))
def test():
    # All agreements, uniformly opposite regions, synthetic warm independent outcomes.
    rng=np.random.default_rng(620479); ids=np.arange(16)*25+7
    cells=np.tile(np.repeat(np.arange(64),64),(16,1))
    a=rng.integers(2,size=(16,24,1),dtype='uint8')
    H=np.where(cells[:,None]<32,a,1-a)
    G=rng.integers(2,size=(16,24,K),dtype='uint8')
    xc,sy,_=collect('04685',H,H[:2,:8],ids,cells)
    xw,warm,_=collect('056',G,G[:2,:8],ids,cells)
    assert sy['primary']['delta']==32 and sy['primary']['capped']==1
    h,q=calc(xc,xw)
    assert h[0]['passes'][0] and not h[1]['passes'][0]
    assert h[2]['passes'][0] and h[4]['passes'][0]
    assert score(np.zeros((2,32,12),dtype='int64'),1,A)[0]==score(np.zeros((2,32,12),dtype='int64'),1,A)[1]
    print('G5 synthetic only',fixed_group(),[x['passes'][0] for x in h])
def run():
    results={};data=[];by=[]
    for T in ['04685','056']:
        ids,cells,H,half=read(T)
        x,results[T],rows=collect(T,H,half,ids,cells)
        data.append(x);by.extend(rows)
    cold,warm=data
    D,S,R=cold
    results['targets']=list(TARGETS)
    results['tests'],results['equiv_components']=calc(cold,warm)
    results['cold_root']=invert(D,S)
    results['cap_root']=invert(np.minimum(D,K),S)
    results['fixed_range_bound']=fixed_group()
    text=json.dumps(results,indent=1,allow_nan=False)+'\n'
    (BASE/'decision.json').write_text(text)
    with (BASE/'starts.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=by[0],lineterminator='\n')
        w.writeheader();w.writerows(by)
    print(text)
if __name__=='__main__':
    if '--test' in sys.argv:test()
    else:run()
