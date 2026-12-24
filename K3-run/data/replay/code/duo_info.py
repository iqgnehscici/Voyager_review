"""Moment test and conversion to bits, independent launches within a start.
All reads of raw records are upstream. This can run on aggregate counts only.
"""
from decimal import Decimal as D, getcontext, ROUND_FLOOR
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import csv,math,json
from itertools import permutations,product
getcontext().prec=65
def dec(a):
    if isinstance(a,F):return D(a.numerator)/D(a.denominator)
    return D(str(a))
def floor6(x):
    return float(x.quantize(D('0.000001'),rounding=ROUND_FLOOR))
def dl(p,q):
    assert 0<=p<=1 and 0<q<1
    return (p*(p/q).ln() if p else D(0))+((1-p)*((1-p)/(1-q)).ln() if p<1 else D(0))
def lo(p,S,recip):
    p=dec(p)
    if not p:return D(0)
    a,b=D(0),p
    for _ in range(116):
        x=(a+b)/2
        if S*dl(p,x)>dec(recip).ln():a=x
        else:b=x
    lower=a.quantize(D('0.000000000001'),rounding=ROUND_FLOOR)
    assert not lower or S*dl(p,lower)>dec(recip).ln()
    return lower
def rate(p,m=169,L=30):
    n=dec(p)*L
    return max(D(0), (n*n.ln()-n+1-dec(m).ln())/(L*D(2).ln())) if n>1 else D(0)
def needed(m,information,S=32,recip=40):
    m=int(m);u=dec(information)
    a,b=D(0),D(1)
    assert rate(1,m)>u
    for _ in range(99):
        x=(a+b)/2
        if rate(x,m)>u:b=x
        else:a=x
    # Solve the inverse test in the p_hat direction.
    minimum_mean=b
    a,b=b,D(1)
    for _ in range(99):
        x=(a+b)/2
        if S*dl(x,minimum_mean)>dec(recip).ln():b=x
        else:a=x
    return float(minimum_mean),float(b)
def assess(p,m,S=32):
    x=lo(p,S,40)
    return dict(hits=str(p),p=float(p),p_lower=floor6(x),bits=floor6(rate(x,m)),logcharge=math.log(m))
def synthetic():
    count=0
    for L in (2,3,4,5):
        perms=np.array(list(permutations(range(L))))
        for choices in product(range(L),repeat=L):
            hit=(np.array(choices)[None,:]==perms).sum(axis=1)
            for a in (2,3,7):
                z=int((a**hit).sum())
                ceil=sum((a-1)**k*(math.factorial(L)//math.factorial(k)) for k in range(L+1))
                assert z<=ceil
                if len(set(choices))==L:assert z==ceil
                count+=1
        # Exact trace formula on deliberately asymmetric, integer arrays.
        g=np.random.default_rng(1000+L)
        U=g.integers(-6,7,(L,4));V=g.integers(-3,9,(L,4))
        A=L*U-U.sum(axis=0);B=L*V-V.sum(axis=0);S=A@B.T
        obs=S[np.arange(L),perms].sum(axis=1)
        assert int(obs.sum())==0 and int((obs**2).sum())*(L-1)==int((S**2).sum())*len(perms)
        def w(X):
            return F(int(((X[:,None,:]-X[None,:,:])**2).sum()),L*(L-1))
        assert w(A+B)-w(A)-w(B)==F(4*int(S.trace()),L-1)
        assert sum(w(A+B[p]) for p in perms)/len(perms)==w(A)+w(B)
    return count
def plan():
    f=Path('results/duo_dev')
    R=list(csv.DictReader(open(f/'start.csv')))
    out=dict(synthetic=synthetic(),power={})
    for code,m,b in [('044',169,2),('056',136,1)]:
        p=[F(row['p_exact']) for row in R if row['m']=='4' and row['shift']=='none' and row['T']==code]
        assert len(p)==40
        x=sum(p)/40
        minmean,threshold=needed(m,b)
        # Before outcome, not a forecast of selection costs using the held-out times.
        rng=np.random.Generator(np.random.PCG64([621527,int(code)]))
        draws=rng.choice([float(i) for i in p],size=(50000,32),replace=True).mean(axis=1)
        reach=np.mean(draws>threshold)
        bound=max(0,1-math.exp(-32*float(dl(D(str(threshold)),dec(x))))) if float(x)>threshold else 0
        summary=dict(n=32,development_mean=float(x),development_range=[float(min(p)),float(max(p))],target_bits=b,
                 grid=m,minimum_true_mean_for_formal_information_bound=minmean,required_observed=threshold,
                 successes_for_no_ties=int(math.floor(threshold*32*30))+1,
                 conservative_power_if_development_mean_holds=bound,empirical_start_power=reach,
                 replicates=50000,empirical_se=math.sqrt(reach*(1-reach)/50000))
        out['power'][code]=summary
    txt=json.dumps(out,indent=2)+'\n';print(txt);(f/'power.json').write_text(txt)
if __name__=='__main__':plan()

