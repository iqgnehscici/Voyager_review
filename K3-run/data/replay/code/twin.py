"""T30 paired-launch camera-robust transfer method. Realized rates are Monte Carlo."""
from math import sqrt,log
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import numpy as np
import tricolor as tc
import restarts as rst
from tricolor import D,Q0,law,batch_counts
from restarts import proj,ci,Map,cent
tc.OUT=Path("results/twin")
w=.08
c=.26
norm=np.array([1,1,-1,-1])
BATCH=64
REPS=4096
names=['exact','exact_50','exact_75','exact_turn','photon','photon_50','photon_75',
       'photon_turn','high','drift','read','both','split_calendar','split_sensor',
       'photon_read','photon_read_turn']
def proofchecks():
    # Worst Poisson covariance normalized by gamma at a permutation vertex.
    vals=[]
    for tile in D:
        A=3*Map.T@np.diag(tile.reshape(-1))@Map
        y=np.linalg.eigvalsh(A)
        assert np.max(abs(y-[0,1,1,2]))<1.e-12
        vals.append(y.tolist())
    # Three independent edge swaps p=1/4, n=3. Difference variables -1,0,1.
    # Sdet=9/(2n)(X_1 X_2 + X_2 X_3 + X_1 X_3).
    n=3
    def rate(x):return F(3,16) if x else F(10,16)
    moments=[0]*4
    for r,s,t in product(range(-1,2),repeat=3):
        v=rate(r)*rate(s)*rate(t)
        S=F(9,2*n)*(r*s+s*t+t*r)
        U=np.eye(3)[[0,1,2]]-np.eye(3)[[1,2,0]]
        W=sqrt(3/(2*n))*(U.T@np.diag([r,s,t])@U)
        z=W.reshape(9)@Map
        assert abs(.5*(norm@z**2)-float(S))<1.e-12
        for j in range(4):moments[j]+=v*S**j
    assert moments[0]==1 and moments[1]==0 and moments[3]==6*F(9,2*n)**3*F(3,8)**3
    return dict(vertices=vals,moments=[str(k) for k in moments])
def config(i):
    g=[0.,.5,.75,1.][i%4] if i<8 else float(i==15)
    photon=4<=i<8 or i>=14
    read=i in (10,11,13,14,15)
    u=2.*photon+read;v=4.*photon+2.*read
    return g,photon,read,u,v
def sim(n,i):
    rng=np.random.default_rng([301256,n,i])
    g,photon,read,u,v=config(i)
    v0=18+81/(4*n)+3*u+.25*u*v
    targets={0:None,3:128,7:256,1:512,6:256}
    valid=i not in (12,13);null=not g and valid
    a0=np.log1p(c*w*w*v0)
    m=BATCH*512
    tests=[16,32,64,128,256,512]
    total={z:[] for z in tests}
    for a in range(REPS//BATCH):
        if i in [9,11,12]:
            y=rng.integers(2,size=m if i==12 else m//2)
            if i!=12:y=y.repeat(2)
            ctr=np.empty((m,6),dtype='int64')
            for j,q in enumerate([.2,.8]):
                ctrl=y==j
                ctr[ctrl]=rng.multinomial(n,law(q,0),size=ctrl.sum())
            X=(ctr@D.reshape((6,9))).reshape(m,3,3)
        elif i==8:
            A=rng.multinomial(n,[1/6]*6,size=m)
            X=(A@D.reshape((6,9))).reshape(m,3,3)
        else:
            X=batch_counts(m,n,Q0,g,rng)
        assert (X.sum(-2)==n).all() and (X.sum(-1)==n).all()
        dif=[]
        for j in (0,1):
            P=rng.poisson(X) if photon else X
            z=proj(P,n).reshape(BATCH,512,4)
            if read:
                if not(j and i==13):noise=rng.standard_normal((BATCH,512,2))
                z[:,:,:2]+=noise
            dif.append((z[:,::2]-z[:,1::2])/sqrt(2))
            if j==0:raw=z
        S=.5*np.sum(norm*dif[0]*dif[1],axis=2)
        e=(np.log1p(w*S+c*w*w*S*S)-a0).cumsum(1)
        assert np.isfinite(e).all()
        for L in tests:
            tot=L//2
            base=raw[:,:L]
            d=((base-base.mean(1,keepdims=True))**2@norm)*.5
            naive=(cent(base,3*n,3*n)>1.6448536)&(d.std(1)>0)
            total[L].append(np.column_stack((e[:,:tot].max(1)>=log(20),e[:,tot-1]>=log(20),naive,
                S[:,:tot].mean(1),(S[:,:tot]**2).mean(1),e[:,tot-1])))
    out=[]
    for L in tests:
        mx,at,nv,avg,sq,lm=np.concatenate(total[L]).T
        y=dict(n=n,case=i,name=names[i],g=g,L=L,reps=REPS,null=null,valid=valid,
            u=u,v=v,v0=v0,ES=avg.mean(),SE=avg.std(ddof=1)/sqrt(REPS),
            E2=sq.mean(),mean_log=lm.mean(),**ci(mx,'cross_'),**ci(at,'fixed_'),**ci(nv,'naive_'))
        expected=2*tc.params(Q0,g)[1] if valid else None
        if i==12: expected=3*n*(.8-.2)**2/4
        if i==13: expected=1.
        y.update(expected=expected,passed=bool(y['cross_rate']>=.8) if targets.get(i)==L else '',
                 flag=bool(null and y['cross_rate']>.065))
        out.append(y)
    return out
def main():
    check=proofchecks()
    rows=[]
    for n in [12,48,192]:
        for i,name in enumerate(names):
            rows.extend(sim(n,i))
            print(n,i,name,rows[-1]['cross_rate'],rows[-1]['ES'],flush=True)
    tc.write("cameras.csv",rows)
    decide=[(a["n"],a["name"],a['L'],a["cross_rate"],a['passed']) for a in rows if a["passed"]!='']
    tc.report("checks.json",dict(proof=check,targets=decide,passed=sum(x[-1] for x in decide),
             records=len(rows),flags=sum(a['flag'] for a in rows),
             max_valid_alarm=max(x['cross_rate'] for x in rows if x['null'])))
if __name__=='__main__':main()

