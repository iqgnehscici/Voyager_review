"""After design lock, independent recomputation of retrieval and rational enclosure of the two lower bounds.
No imports from the scoring pipeline. Portable from the saved integer tables.
"""
from fractions import Fraction as F
import math, json, csv, hashlib
import numpy as np
from pathlib import Path
root=Path('results/duo')
def atanh(x,n=32):
    # 0 <= x <= 1/3. Bound the omitted terms by a geometric series.
    assert F(0)<=x<=F(1,3)
    term=x;s=F(0)
    for i in range(n):
        s+=2*term/(2*i+1)
        term*=x*x
    return s,s+2*term/((2*n+1)*(1-x*x))
lo2,hi2=atanh(F(1,3))
def logpair(x):
    assert x>0
    if x<1:
        a,b=logpair(1/F(x))
        return -b,-a
    k=0;y=F(x)
    while y>=2:y/=2;k+=1
    a,b=atanh((y-1)/(y+1))
    return k*lo2+a,k*hi2+b
def witness(phat,g,p6,i6):
    # Find endpoints rationally independent of the recorded decimal solution.
    # The strict outer brackets are certified using series bounds.
    a,b=0.,float(phat)
    def fm(y):
        p=float(phat)
        return 32*(p*math.log(p/y)+((1-p)*math.log((1-p)/(1-y)) if p<1 else 0))-math.log(40)
    for _ in range(60):
        u=(a+b)/2
        if fm(u)>0:a=u
        else:b=u
    delta=10**13
    m=math.floor(b*delta)
    L,H=F(m-2,delta),F(m+2,delta)
    assert F(1,30)<L<H<phat
    for i,q in [(0,L),(1,H)]:
        k=phat*logpair(phat/q)[i]
        if phat<1:k+=(1-phat)*logpair((1-phat)/(1-q))[i]
        assert (1-2*i)*(32*k-logpair(40)[1-i])>0
    def info(q,j):
        n=30*q
        return (n*logpair(n)[j]-n+1-logpair(g)[1-j])/(30*logpair(2)[1-j])
    def floor6(x):return int(x*10**6)
    # The locked algorithm rounds the lower p to 12 decimals before conversion.
    loss=F(1,10**12)
    low,high=info(L-loss,0),info(H,1)
    assert low>0 and high>=low
    assert floor6(low)==floor6(high)==floor6(F(str(i6)))
    assert floor6(L-loss)==floor6(H)==floor6(F(str(p6)))
    return dict(root_rational_bracket=[str(L),str(H)],microbits_lower=floor6(low),microbits_upper=floor6(high)+1)
def check():
    start=list(csv.DictReader((root/'start.csv').open()))
    index={(x['T'],int(x['id']),x['view'],int(x['m']),x['shift']):x for x in start}
    assert len(index)==1280
    decision=json.loads((root/'decisions.json').read_text())
    total={'044':F(0),'056':F(0)}
    names=Path("checks/G10_names.json")
    assert hashlib.sha256(names.read_bytes()).hexdigest()=='6f919b52d4e796970a4cfbd6dc71b114f8fa5b2401d3529b7d0e14663a9f1112'
    catalog=json.loads(names.read_text())
    singles=0
    store={}
    with np.load(root/'tables.npz',allow_pickle=False) as h:
        later={k:h[k] for k in h.files}
    for u,(temp,k) in enumerate(zip(later['T'],later['id'])):
        B=later['order'][u]
        assert (temp,k)==(catalog[u]['T'],catalog[u]['id'])
        assert list(B)==list(np.random.default_rng([621524,int(temp),int(k)]).permutation(30))
        orig=[B.tolist().index(i) for i in range(30)]
        for l,(view,m,d) in enumerate(later['layout']):
            row=index[temp,int(k),view,int(m),d]
            # Return to the unblinded order, find best score by pairwise dominance.
            s=later['S'][u,l][:,orig].tolist()
            a=later['a'][u,l].tolist()
            b=later['b'][u,l][orig].tolist()
            def good(r,i):
                if any(j>r[i] for j in r):return F(0)
                return F(1,r.count(r[i]))
            def cos(r,i):
                if not any(r):return F(1,30)
                if r[i]<=0:return F(0)
                z=F(r[i]**2,b[i])
                pos=[F(r[j]**2,b[j]) for j in range(30) if r[j]>0]
                return F(1,pos.count(z)) if max(pos)==z else F(0)
            p=sum(good(r,i) for i,r in enumerate(s))/30
            q=sum(cos(r,i) for i,r in enumerate(s))/30
            assert p==F(row['p_exact']) and float(q)==float(row['p_cos'])
            if (view,int(m),d)==('last',4,'none'):total[temp]+=p/32
            # Direct reconstruction of paired W as an average over unordered release pairs.
            # Off-diagonal within-species products are unavailable, so sum those by centering.
            cross=sum(s[i][i]+s[j][j]-s[i][j]-s[j][i] for i in range(30) for j in range(i))
            A=F(30*sum(a),435*(30*3277)**2);C=F(30*sum(b),435*(30*819)**2)
            D=F(2*cross,435*30**2*3277*819)
            assert float(A+C+D)==float(row['AB']) and float(D)==float(row['delta'])
            assert not any(map(sum,s)) and not any(map(sum,zip(*s)))
            energy=sum(v*v for r in s for v in r)
            z=math.sqrt(29/energy)*sum(r[i] for i,r in enumerate(s)) if energy else 0.
            assert abs(z-float(row['z']))<1.e-12
            store.setdefault((temp,view,int(m),d),[]).append((p,z,D,A+C+D,energy))
            singles+=sum(r.count(max(r))==1 for r in s)
    def val(t,m=4,d='none',v='last'):
        r=store[t,v,m,d]
        assert len(r)==32
        p,z,delta,w,c=zip(*r)
        return sum(p)/32,math.fsum(z)/32,sum(delta)/sum(w) if sum(w) else None,sum(c)
    cold=val('044');warm=val('056')
    checks=dict(A=cold[0]>=F(90,100) and cold[1]>=12 and cold[2]>=F(22,100),
                B=warm[0]>=F(75,100) and cold[0]-warm[0]>=F(3,100) and cold[2]-warm[2]>=F(4,100),
                C=all(val(t)[0]-val(t,2)[0]>=F(1,4) for t in total),
                D=all(max(val(t,4,'far')[0],val(t,4,'none','speed')[0])<=F(8,100) for t in total),
                E=all(val(t,m)[0]==F(1,30) and val(t,m)[3]==0 for t in total for m in (1,64)))
    assert checks==decision['checks']
    out=dict(contrasts=checks,panels=len(index),queries=30*len(index),unique_maxima=singles,check={})
    for t,p in total.items():
        res=decision['population'][t]
        assert p==F(res['hits'])
        out['check'][t]=witness(p,{'044':169,'056':136}[t],res['p_lower'],res['bits'])
    s=json.dumps(out,indent=2)+'\n'
    (root/'audit.json').write_text(s)
    print(s)
if __name__=='__main__':check()

