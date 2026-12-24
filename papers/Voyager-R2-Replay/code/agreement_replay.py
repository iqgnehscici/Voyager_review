"""T28. Conditional fidelity of a return-count sketch on previously opened binary data."""
import csv
from pathlib import Path
import numpy as np
from regional_returns import pair_inputs,log_e,BETS
from scipy.special import logsumexp

def scores(D,A,u):
    # D is exact numerator/k. A estimates the agreeing fraction.
    d=D[None]/u+A
    S=[]
    for b in BETS:
        P=(1-b+b*d).prod(-1).mean(-1)
        assert np.all(P>0)
        S.append(np.log(P))
    return np.stack(S,axis=-1)
def combine(x,sc):
    a=x if sc==0 else x[:,1:2]
    return (logsumexp(a,axis=(1,2))-np.log(np.prod(a.shape[1:])))/np.log(10)
def fine_counts(h,c,i):
    p=np.random.default_rng([620431,50,int(i),2])
    P=np.array([p.permutation(24) for _ in range(32)]).reshape(-1,12,2)
    f=c[2];m=int(f.max()+1)
    nd=np.bincount(f,minlength=m)
    assert nd.max()<=16
    comp=np.zeros((2,m),int)
    for j,b in enumerate(c[:2]):
        comp[j,f]=b
        assert np.array_equal(comp[j,f],b)
    # Prepare sorted reductions, fine -> medium -> coarse.
    perm=np.lexsort((comp[1],comp[0]))
    b4=np.flatnonzero(np.r_[True,np.diff(comp[1,perm])!=0])
    b2=np.flatnonzero(np.r_[True,np.diff(comp[0,perm[b4]])!=0])
    assert len(b4)==64 and len(b2)==8
    eq=h[P[...,0]]==h[P[...,1]]
    tc=np.array([np.bincount(f[row],minlength=m)[perm] for row in eq.reshape(-1,h.shape[1])]).reshape(32,12,m)
    return tc,b4,b2

def run(g):
    data=np.load(f'results/replay/G{g}_binary.npz',allow_pickle=False)
    h,c,ids=(data[k] for k in ['h','cells','id'])
    stat,_=pair_inputs(h,c,ids)
    assert np.array_equal(stat,np.load(f'results/depth/G{g}_stat.npz')['obs'][:,0])
    k=h.shape[-1];assert k==4096
    branches=[(mode,u) for mode in ('signs','one') for u in (1,1.1)]
    out={a:np.zeros((512,3,4)) for a in branches}
    for row,(hs,cs,i) in enumerate(zip(h,c,ids)):
        tc,b4,b2=fine_counts(hs,cs,i)
        mt=(2**tc-1).astype('uint16')
        eq=tc.sum(-1)
        assert np.array_equal(eq/k,1-stat[row,0,1])
        for block in range(32):
            rng=np.random.default_rng([282012,g,block,int(i)])
            signs=rng.integers(0,65536,size=(16,)+tc.shape,dtype='uint16')
            sums=np.bitwise_count(signs&mt).astype('int16')*2-tc.astype('int16')
            medium=np.add.reduceat(sums,b4,axis=-1,dtype='int16')
            coarse=np.add.reduceat(medium,b2,axis=-1,dtype='int16')
            A=np.stack([np.square(x,dtype='int32').sum(-1) for x in (coarse,medium,sums)],axis=1)/k
            one=(rng.integers(k,size=(16,32,12))<eq)[:,None].astype(float)
            for mode,u in branches:
                out[mode,u][16*block:16*block+16]+=scores(stat[row,:,0],A if mode=='signs' else one,u)
    for mode,u in branches:
        for sc in (0,4):
            base=log_e(stat if not sc else stat[:,1:2],u)/np.log(10)
            v=combine(out[mode,u],sc)
            for j,y in enumerate(v):
                yield dict(g=g,mode=mode,u=u,scale=sc,replica=j,base=base,log10_e=y,attenuation=y-base)
def save(name,rows):
    with Path('results/replay',name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
if __name__=='__main__':
    rows=[];summary=[]
    for g in (2,4):
        v=list(run(g));rows.extend(v)
        for i in range(0,len(v),512):
            x=v[i];z=np.array([q['attenuation'] for q in v[i:i+512]])
            p=10**z;lo,med,hi=np.quantile(z,[.05,.5,.95])
            summary.append(dict(g=g,mode=x['mode'],u=x['u'],scale=x['scale'],base=x['base'],q05=lo,
                            median=med,q95=hi,mean_ratio=p.mean(),se_ratio=p.std(ddof=1)/np.sqrt(len(p))))
        print('done',g,flush=True)
    save('masks.csv',rows);save('mask_summary.csv',summary)

