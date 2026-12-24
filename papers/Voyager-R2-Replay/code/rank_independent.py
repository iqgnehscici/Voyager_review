"""Independent aggregate validation on the already opened G6 records.
No primary functions imported. Checks are diagnostics, not extra confidence claims.
The second test enumerates the constructed emulator laws in rational arithmetic."""
from fractions import Fraction as F
from math import comb
from itertools import product
from pathlib import Path
import csv,json
import numpy as np
dest=Path("results/crosspairs")
def distinct_scores(items):
    # sum_{l<r} ||Y_l-Y_r||^2
    return len(items)*sum(int(z)**2 for row in items for z in row)-sum(sum(map(int,col))**2 for col in zip(*items))
def check_starts():
    # Reconstruct one total across pairs using per-comparison Bernoulli counts,
    # rather than counts of permutation inversions on individual pairs.
    with (dest/'paired.csv').open() as f:rows=list(csv.DictReader(f))
    errD=errW=errK=0.
    with (dest/'decomposition.csv').open() as f:comp=list(csv.DictReader(f))
    count=ne=0
    for t in ('04685','056'):
        with np.load(f'results/ranks/T{t}.npz',allow_pickle=False) as z:
            for sid,types,c8,h in zip(z['id'],z['species'],z['cells8'],z['rank']):
                C=(c8.astype(int)//128)*16+((c8//16)%4)*4+(c8%8)//2
                m=len(h)
                Y=np.zeros((m,64),np.int64)
                w=0;D=F(0)
                take=lambda r:r['T']==t and int(r['id'])==sid and r['d']=='4' and r['mode']=='main'
                row,=filter(take,rows)
                for a in (0,1):
                    x=types==a;g=C[x];r=h[:,x];n=len(g)
                    # check star via direct 64 by 64 eigenvalues; rounding independent of secular bisection
                    p=np.bincount(g,minlength=64)/n
                    i=np.argmin(np.where(p>0,p,2))
                    V=np.eye(64)-np.eye(64)[i]
                    scale=int(np.ceil(1e6*np.linalg.eigvalsh((V.T*p)@V)[-1]))
                    assert scale>0
                    tot=0
                    for lo in range(0,n,72):
                        u=(r[:,lo:lo+72,None]>r[:,None,:]).sum(axis=0,dtype=np.int16)
                        diff=(u*(m-u))*(g[lo:lo+72,None]!=g[None,:])
                        tot+=int(diff.sum())
                    assert tot%2==0
                    tot//=2
                    ne+=int(n*n-(np.bincount(g)**2).sum())//2
                    part,=[v for v in comp if take(v) and int(v['species'])==a]
                    assert int(round(float(part['lambda_up'])*10**6))==scale
                    K=tot/comb(m,2)
                    errK=max(errK,abs(K-float(part['K'])))
                    D+=F(tot*scale,n*10**6)
                    for i in range(m):np.add.at(Y[i],g,r[i].astype(np.int64)*(3277*819//n))
                W=F(distinct_scores(Y),(3277*819)**2)
                errW=max(errW,abs(float(W/comb(m,2))-float(row['W'])))
                errD=max(errD,abs(float(D/comb(m,2))-float(row['D'])))
                count+=1
    assert count==32 and max(errW,errD,errK)<1e-8
    return dict(panels=count,particle_pairs=ne,max_abs_errors=dict(W=errW,D=errD,K=errK))
def law(B,m,a,pmix):
    """p for a group taking the high rank. Explicit joint comparison and cell laws."""
    ng=m//a
    weights=[F(0)]*(ng+1)
    first=second=0
    for u,w in pmix:
        for j in range(ng+1):
            weights[j]+=w*comb(ng,j)*u**j*(1-u)**(ng-j)
        first+=w*u;second+=w*u*u
    assert sum(weights)==1
    V=F(0)
    for j in range(ng+1):
        for i in range(ng+1):
            # Both runs have the same ordering of passive sites.
            # Each moving particle that goes high passes (B-1)*m passive particles.
            dy=[F(a*(i-j)*(B-1),B)]+[F(a*(j-i),B)]*(B-1)
            V+=sum(x*x for x in dy)*weights[i]*weights[j]
    J=2*first*(1-first)*F(m*m*(B-1),B*m)
    expl=2*(second-first*first)*m*m*F(B-1,B)
    return V,J,expl
def equality():
    n=0;positive=0;rat=0
    for B,m,a in product((2,3,7),(2,4,6,8,12),(1,2,3,4,6)):
        if m<=a or m%a:continue
        p=F(1,10)
        for i in range(10,24):
            q=F(i,100)
            ratio=q*(1-q)/(p*(1-p))
            target=a*ratio/(2-ratio)
            r=(target-a)/(m-a)
            if not 0<=r<=1:continue
            v,j,x=law(B,m,a,[(p,1-r),(F(1),p*r),(F(0),(1-p)*r)])
            w,k,_=law(B,m,a,[(q,F(1))])
            assert v/j==target and w/k==a and x/v==(1-a/target)/(1-F(a,m))
            assert 1-w/v==k/j-1==(target-a)/(target+a)
            n+=1;positive+=target>a;rat=max(rat,target)
    return dict(cases=n,positive=positive,largest=str(rat))
def convert():
    # Explicit numerical consequences of the G6 lower endpoint, no new decision.
    best=json.loads((dest/'decision.json').read_text())['inversion']['120']['lo']
    z=json.loads((dest/'geometry.json').read_text())['04685_4']
    x,M=F(str(best)),F(str(z['M_up']))
    out=[]
    for b in [1,z['Bball_up'],2,3]:
        a=F(str(b));out.append(dict(a=b,explained=float((1-a/x)/(1-a/M)),
                                      matched=float(1-a/x),max_error=float((x-a)/(x+a))))
    return out
if __name__=='__main__':
    report=dict(exact=equality(),aggregate=check_starts(),consequences=convert())
    o=json.dumps(report,indent=2,allow_nan=False)+'\n'
    (dest/'independent.json').write_text(o);print(o)

