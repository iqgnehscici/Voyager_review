"""Independent CPU verification of the empirical power gate using compact validation measurements.
NumPy only. No use of the GPU implementation or simulation code. Assumes the base validation designs."""
from verify_decisions import matching,bootcounts,infile
import numpy as np,sys,csv,hashlib,json,time,math
from pathlib import Path

def excluded(V,view,draw):
    w,d=V[view+'_W'],V[view+'_D']
    h=V[view+'_a1']
    b=V[view+'_B_D']
    n=draw.shape[1]
    m=matching(n,24)
    # Build pairs before resampling validation starts. Each sampled position has its own matching.
    c=[]
    for index in draw:
        u=np.max(h[index])*11/9 if view=='raw'else 1.
        wd=(w[index]/u-d[index])/max(b[index])
        x=np.take_along_axis(wd,m.reshape(n,-1),axis=1).reshape(n,32,12)
        q=np.zeros(4)
        assert x.min()>=-1-1e-14
        for j,bet in enumerate((.25,.5,.9,1.)):
            totals=(1+bet*x).prod(2).mean(1)
            with np.errstate(divide='ignore'):q[j]=np.log(totals).sum()
        c.append(np.logaddexp.reduce(q)>np.log(400.))
    return np.array(c,dtype=bool)
def interval_fast(C,mu,X,v,n):
    log=np.log(mu)@v
    # Re-evaluate the influence of each of the 16 empirical points, including repeated points.
    inf=(v/mu)@X.T
    se=np.sqrt(np.einsum('ij,ij,ij->i',C,inf,inf)/(n*(n-1)))
    if se.min()<1e-14:return (np.nan,np.nan)
    # The 1% and 99% empirical quantiles use interpolation.
    t=(log[1:]-log[0])/se[1:]
    k=np.array([.01,.99])*(len(t)-1)
    i=k.astype(int)
    p=np.partition(t,np.r_[i,i+1])
    t1,t2=p[i]+(k-i)*(p[i+1]-p[i])
    return np.exp(log[0]-se[0]*np.array([t2,t1]))
def verify(tag,n=80):
    start=time.perf_counter()
    base=Path('results','review',tag+'-val')
    dist=Path('results',tag,'design')
    with np.load(base/'measurements.npz')as a:data={k:a[k]for k in a.files}
    assert np.array_equal(data['ids'],np.arange(16))
    ref={v['claim']:int(v['passed']) for v in infile(dist,'power.csv') if int(v['n'])==n and v['stress']=='base'}
    assert len(ref)==14
    seed=int.from_bytes(hashlib.sha256(f'231223|power-design|{n}'.encode()).digest()[:8],'little')
    idx=np.random.default_rng(seed).integers(16,size=(2000,n))
    count={}
    keep=np.ones(len(idx),dtype=bool)
    for v in ['raw','group']:
        ok=excluded(data,v,idx)
        count[v]=int(ok.sum());keep&=ok
        assert count[v]==ref[v]
        print(tag,n,v,count[v],round(time.perf_counter()-start,1),flush=True)
    # An independent reconstruction of all reported binary base indicators.
    # The full decision is determined by matching the 14 success counts for the same 2000 draws.
    select=lambda a,v,k:data[f'mean_{a}_{v}_{k}']
    sets={}
    for label in ('E2','E4'):
        x=np.column_stack([select(a,'cage',k) for a in ('MD',label)for k in ('W','D')])
        sets[label]=(x,np.array([1.,-1.,-1.,1.]))
    for v in ('raw','cage','transfer'):
        for k in ('W','D'):
            x=np.column_stack([select(a,v,k)for a in ('L','MD')])
            sets[v+k]=(x,np.array([1.,-1.]))
    C=bootcounts(n)
    eye=np.eye(16)
    passed={k:np.zeros(len(idx),bool)for k in sets}
    for i,ids in enumerate(idx):
        # Collapse repeated positions to a frequency for each original validation geometry.
        weights=C@eye[ids]
        for key,(x,v) in sets.items():
            lo,hi=interval_fast(weights,(weights@x)/n,x,v,n)
            if key[0]=='E':passed[key][i]=lo>1.20
            else:
                eps=.15 if key.startswith('transfer')else .1
                passed[key][i]=(lo>1-eps and hi<1+eps)
        if (i+1)%200==0:print(tag,n,'paired bootstrap',i+1,round(time.perf_counter()-start,1),flush=True)
    passed['physics']=keep&passed['E2']&passed['E4']
    passed['L']=passed['rawW']&passed['rawD']&passed['cageW']&passed['cageD']
    passed['transfer']=passed['transferW']&passed['transferD']
    passed['joint_available']=passed['physics']&passed['L']&passed['transfer']
    count.update({q:int(v.sum())for q,v in passed.items()})
    assert count==ref,(count,ref)
    print('Verified base design',tag,n,count,flush=True)
    if (dist/f'cpu-{n}.json').exists():
        assert json.loads((dist/f'cpu-{n}.json').read_text())['passed']==count
    else:
        (dist/f'cpu-{n}.json').write_text(json.dumps(dict(case=tag,n=n,studies=len(idx),equal=True,passed=count,
            validation_sha=hashlib.sha256((base/'measurements.npz').read_bytes()).hexdigest(),
            table_sha=hashlib.sha256((dist/'power.csv').read_bytes()).hexdigest()),indent=2)+'\n')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O.')
    verify(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 80)
