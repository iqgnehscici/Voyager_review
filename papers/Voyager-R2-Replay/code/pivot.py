"""T23A. Synthesis of endpoints using ordinary pairwise exchanges."""
from tricolor import *
import tricolor,math
from scipy.stats import binom
from collections import Counter
from fractions import Fraction
tricolor.OUT=Path('results/repeats')
def heat(m,b):
    # Repeated independent fair transpositions. Joint fate of all old colors.
    # The marginal donors and the mass conditioned on clean pivots evolve together.
    a=np.zeros((2,2**b));a[:,0]=1.
    bits=np.arange(2**(b+1))
    # Use bit b for the newly arriving old color.
    total=0.
    for i in range(m):
        x=np.column_stack([np.zeros_like(a),a])
        for j in range(b):
            sw=((bits>>j)^(bits>>b))&1
            x=.5*(x+x[:,bits^(sw<<b)^(sw<<j)])
        d=x.shape[1]//2
        total+=x[0,d:].sum()
        a=x[:,:d].copy();a[0]+=x[0,d:]
    pred=binom.cdf(np.arange(m),np.arange(m)+b,.5).sum()
    assert abs(a[0].sum()-1)<1e-14
    return dict(m=m,M=b,wrong=total,pred=pred,residual=abs(total-pred),pclean=a[1].sum())
def chain(m,b):
    # Integer path counts on 3 colors; the indicator of a clean first sweep is retained.
    states={((0,)*m+(1,)*b+(2,)*b,True):1}
    for stage in range(2):
        for i in range(m):
            for j in range(m+stage*b,m+(stage+1)*b):
                temp=Counter()
                for (z,ok),v in states.items():
                    x=list(z);x[i],x[j]=x[j],x[i]
                    temp[z,ok]+=v;temp[tuple(x),ok]+=v
                states=temp
        if not stage:
            states={(z,not (0 in z[:m])):v for (z,ok),v in states.items()}
    both=correct=0
    den=1<<(2*m*b)
    assert sum(states.values())==den
    for (z,ok),v in states.items():
        both+=v*int(ok and set(z[:m])=={2})
        correct+=v*int(set(z[:m])=={2} and z[m:m+b].count(0)==m and z[m+b:].count(1)==m)
    res=Fraction(both,den)
    assert both==correct
    return dict(m=m,M=b,exact=str(res),success=float(res),states=len(states))
def decompose(K):
    n=K[0].sum()
    d=K-n*np.eye(len(K),dtype=int)
    assert not np.any(d.sum(1)) and not np.any(d.sum(0))
    # row i with its original color i, positive transfers i to row j
    out=[]
    while np.any(d):
        i=int(np.flatnonzero(np.diag(d)<0)[0])
        seq=[i]
        while True:
            j=int(np.flatnonzero(d[:,seq[-1]]>0)[0])
            if j in seq:break
            seq.append(j)
        cyc=seq[seq.index(j):]
        m=min(d[l,t] for t,l in zip(cyc,cyc[1:]+cyc[:1]))
        out.append((cyc,int(m)))
        for t,l in zip(cyc,cyc[1:]+cyc[:1]):d[l,t]-=m;d[t,t]+=m
    return out
def assess(K,r):
    n=int(K[0].sum());b=math.ceil(sqrt(n)*log(n))
    need=np.zeros(3,dtype=int);val=0.;bound=0.
    check=n*np.eye(3,dtype=np.int64)
    cuts=decompose(K)
    for cyc,m in cuts:
        need[cyc]+=m;need[cyc[1:]]+=b
        for col,row in zip(cyc,cyc[1:]+cyc[:1]):
            check[row,col]+=m;check[col,col]-=m
        val+=(len(cyc)-1)*m*binom.cdf(m-1,2*m+b-1,.5)
        bound+=(len(cyc)-1)*m*exp(-(b+1)**2/(2*(2*m+b-1)))
    assert np.array_equal(check,K)
    return dict(n=n,rep=r,target=' '.join(map(str,K.ravel())),reserve=b,cycles=len(cuts),
                 max_budget=need.max(),eligible=bool(max(need)<=n),
                 conditional_union_bound=min(1.,val),hoeffding=min(1.,bound))
def main():
    heatlist=[heat(m,M) for m in range(1,8) for M in range(m,m+7)]
    c=chain(3,5)
    c['resid']=abs(c['success']-heat(3,5)['pclean']**2)
    assert max(t['residual'] for t in heatlist)<2e-12 and c['resid']<2e-12
    write('sweep.csv',heatlist)
    caps=[];nums={}
    for n in (30,90,300,900):
        rng=np.random.default_rng([53231,n])
        for r in range(24):
            K=np.full((3,3),n//9)+np.eye(3,dtype=int)[np.array([rng.permutation(3) for _ in range(n-3*(n//9))])].sum(axis=0)
            caps.append(assess(K,r))
        nums[n]=sum(x['eligible'] for x in caps[-24:])
    for j in range(3,9):
        n=3*10**j;caps.append(assess(np.full((3,3),n//3),-1))
    write('reserve.csv',caps)
    a=[]
    for n in (12,48,192,768,3072,12288):
        m=math.ceil(sqrt(n));d=n//(3*m);s=d//2
        for p,err,deg in [('pivot',.75**d,d),('paths',1/(s+1)**2,2)]:
            a.append(dict(n=n,m=m,channel=p,donors=d if p=='pivot' else 2*s,
                          degree=deg,feasible=bool((d if p=='pivot' else s)>0 and m<=n//3),
                          probability=(1-err)**m,upper=min(1.,m*err)))
    write('pivots.csv',a)
    report('sweep.json',dict(max_error=max(x['residual'] for x in heatlist),chain=c,budget=nums,large=[v['eligible'] for v in caps[-6:]]))
if __name__=='__main__':main()
