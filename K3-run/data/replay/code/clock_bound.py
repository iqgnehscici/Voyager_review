"""T37. Exact polynomial upper envelope, feasible-grid lower envelope.
Check direct score laws before opening the finite-horizon dynamic program.
"""
import math,csv,json,hashlib,subprocess,tempfile,sys
from fractions import Fraction as Q
from pathlib import Path
from math import comb,prod,lcm
from itertools import product,chain
from functools import lru_cache
from collections import Counter,defaultdict
from restore_exact import D,rows,lawkernel
from finite_decision import full,thin
from boundary import by_precision,OUT,write
M=2**31
ran=range(-27,28)
r=Q(7,8); t=Q(15,64)
Y=Q(24,17)
DAYS=[1,16,64,256,1024]
def score(z):
    ans=0
    for a,b in ((0,1),(1,2),(2,0)):
        for i,j in ((0,1),(1,2),(2,0)):
            ans+=z[3*a+i]*z[3*b+j]-z[3*a+j]*z[3*b+i]
    return ans
@lru_cache(None)
def sums(k):
    z=list(chain.from_iterable(rows(k,6)))
    m=Counter()
    for w in product(*(range(j+1) for j in z)):
        if sum(w)==9:m[score(w)]+=prod(comb(i,j) for i,j in zip(z,w))
    assert sum(m.values())==comb(18,9) and min(m)>=-27 and max(m)<=27
    return m
@lru_cache(None)
def critical(k):
    L=lawkernel(k,6,((6,0,0),(0,4,2),(0,2,4)))
    p=Counter()
    for ind,u in L.items():
        for v,b in sums(ind).items():p[v]+=b*u
    assert sum(p.values())==comb(18,9)*720**3
    return p

def bern(alt):
    # Use x=q for null; x=q/(7/8), y=(delta−15/64)/((7/8)^2−q^2) for alternative.
    # Absorb the binomial basis weights until the final step.
    d=1 if alt else 0
    law={(0,0,0,0,0,0):1}
    for a in range(6):
        atoms=[]
        for u,v in product(range(3),range(d+1)):
            q=(r if alt else Q(1))*u/2
            e=Q(u==2)*(r*r if alt else 1)
            h=e+(t+(r*r-e)*v if d else 0)
            weights=[]
            for j,T in enumerate(D[:,:2,:2].reshape((6,4)).tolist()):
                p=(1-h if j>=3 else 1+h+q*(6*int(j==a%3)-2))*64
                assert p.denominator==1 and p>=0
                weights.append(int(p))
                if p:atoms.append((tuple(T)+(u,v),int(p)*comb(2,u)))
            assert sum(weights)==384
        out=defaultdict(int)
        for k,p in law.items():
            for key,val in atoms:out[tuple(a+b for a,b in zip(key,k))]+=p*val
        law=dict(out)
    ctrl=defaultdict(Counter)
    for z,mass in law.items():
        counts=ctrl[z[4:]]
        for s,p in critical(z[:4]).items():counts[s]+=p*mass
    wt=384**6*720**3*comb(18,9)
    cs=[]
    for i in range(13):
        a=[]
        for j in range(6*d+1):
            den=wt*comb(12,i)*comb(6*d,j)
            g=ctrl[i,j]
            assert sum(g.values())==den
            cr=[Q(g[s],den) for s in ran]
            pred=Y*(t+r*r*(1-Q(i*(i-1),12*11))*Q(j,6)) if alt else Q(0)
            assert sum(s*w for s,w in zip(ran,cr))==pred
            a.append(cr)
        cs.append(a)
    return cs

def interpolate(a,p):
    # Scalar or element of Q[sqrt 3] coded as a,b for a+b sqrt 3.
    def add(g,h):return g[0]+h[0],g[1]+h[1]
    def mult(g,h):return g[0]*h[0]+3*g[1]*h[1],g[0]*h[1]+g[1]*h[0]
    def evalpoly(v):
        if not isinstance(p,tuple):
            return sum(x*comb(len(v)-1,i)*p**i*(1-p)**(len(v)-1-i) for i,x in enumerate(v))
        cur=[(x,Q(0)) for x in v]
        for _ in range(1,len(v)):
            cur=[add(mult((1-p[0],-p[1]),l),mult(p,h)) for l,h in zip(cur,cur[1:])]
        return cur[0]
    return [evalpoly(v) for v in zip(*a)]

def grid(net,alt):
    qvals=[Q(0),Q(1,4),Q(1,2),(Q(0),Q(1,3)),Q(3,4),r]+([] if alt else [Q(1)])
    for q in qvals:
        x=r if alt else Q(1)
        u=(q[0]/x,q[1]/x) if isinstance(q,tuple) else q/x
        for y in ([0,-1] if alt else [0]):
            yield interpolate([g[y] for g in net],u)

def ref(net,alt):
    law,z=full(6,.5 if alt else 0,1)
    for k in range(18,9,-1):law=thin(law,k);z*=k
    track=defaultdict(lambda:(0,0))
    for k,(a,b) in law.items():
        v=score(k);x,y=track[v];track[v]=x+a,y+b
    # Evaluate the Bernstein tensor exactly at q=1/sqrt3, h=q (alternative)
    u=(Q(0),Q(1,3)/r) if alt else (Q(0),Q(1,3))
    stage=[]
    for g in net:
        if not alt:stage.append(g[0])
        else:
            # y=(q-q^2-t)/(r^2-q^2)
            v=((-Q(1,3)-t)/(r*r-Q(1,3)),Q(1,3)/(r*r-Q(1,3)))
            stage.append(interpolate(g,v))
    if not alt:vals=interpolate(stage,u)
    else:
        A=interpolate([[s[0] for s in v] for v in stage],u)
        B=interpolate([[s[1] for s in v] for v in stage],u)
        vals=[(s+3*l,h+k) for (s,h),(k,l) in zip(A,B)]
    assert all((a*z,b*z)==track[s] for s,(a,b) in zip(ran,vals))

def half(row):
    seq=[list(row)];v=list(row)
    for i in range(1,len(row)):
        v=[[(x+y)/2 for x,y in zip(a,b)] for a,b in zip(v,v[1:])]
        seq.append(v)
    return [g[0] for g in seq],[g[-1] for g in seq[::-1]]
def subdivide(net):
    # de Casteljau subdivision in x and y.
    for p in (0,1):
        for row in zip(*(half(line)[p] for line in zip(*net))):
            if len(row)==1:yield row[0]
            else:
                for v in half(row):yield from v

def to_int(q,up):
    if isinstance(q,tuple):
        a,b=q;d=lcm(a.denominator,b.denominator)
        l,h=by_precision(int(a*d),int(b*d),d,1<<130)
        # Bound pi*2^31 without approximation to sqrt(3).
        return -(-h//(1<<99)) if up else l>>99
    v=q*M
    return math.ceil(v) if up else math.floor(v)
def tocase(net,alt,up,B,steps=1024,fine=False):
    opts=[g for row in net for g in row] if up else list(grid(net,alt))
    if up and fine:opts=list(subdivide(net))
    mat=sorted(set(tuple(to_int(v,up) for v in g) for g in opts))
    assert all(min(x)>=0 and max(x)<=M and (M<=sum(x)<=M+55 if up else M-55<=sum(x)<=M) for x in mat)
    return (up,B,steps,-1 if alt else 1,mat)
def bound(cases):
    with tempfile.TemporaryDirectory(dir='build') as tmp:
        p=Path(tmp)/'in'
        with p.open('w') as f:
            print(len(cases),file=f)
            for up,B,L,sign,m in cases:
                print(int(up),B,L,len(m),sign,file=f)
                for r0 in m:print(*r0,file=f)
        val=subprocess.check_output(['build/clock_dp',p],text=True)
        out={}
        for v in val.strip().splitlines():
            i,j,x,left,right=map(int,v.split())
            out[i,j]=(x,left,right)
        return out
def check():
    # An independent adaptive exact-rational recursion.
    arms=[]
    for z in [[(-1,2),(2,1)],[(0,3),(2,1)],[(-1,1),(0,1),(1,3)]]:
        arms.append([Q(dict(z).get(s,0),sum(x[1] for x in z)) for s in ran])
    cases=[]
    for sign,up in product([1,-1],[0,1]):
        cases.append((up,50,3,sign,[[to_int(x,up) for x in k] for k in arms]))
    out=bound(cases)
    @lru_cache(None)
    def val(t,x,sign):
        if t==0:return Q(x<=0)
        return max(sum(v*val(t-1,x-s*sign,sign) for v,s in zip(a,ran) if v) for a in arms)
    for (i,t),(x,_,_) in out.items():
        c=math.ceil(Q(45*t,272));sign=cases[i][3]
        z=val(t,c if sign==1 else 1-c,sign)*M
        assert abs(x-z)<15 and (x>=z)==True if cases[i][0] else abs(x-z)<15 and x<=z
    assert len(out)==12
def prep():
    check()
    nets=[bern(alt) for alt in [False,True]]
    for alt,net in enumerate(nets):
        ref(net,alt)
        list(tocase(net,alt,False,1400))
        # Test dyadic subdivision exactly on a dyadic pair.
        for row in net:
            p1,p2=half(row)
            assert interpolate(p1,Q(1,2))==interpolate(row,Q(1,4))
            assert interpolate(p2,Q(1,2))==interpolate(row,Q(3,4))
    print("preflight passed: normalization, all means, exact grid vectors, direct laws, dyadic split, Bellman")
    return nets

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    nets=prep()
    if '--check' in sys.argv:return
    fprev=json.load((OUT/'finite_decisions.json').open())
    oracle={w['L']:w for w in fprev['targets'] if w['r']==1 and w['g']==.5}
    records=[]
    for fine in [False,True]:
        B=2000 if fine else 1400
        cases=[tocase(net,alt,up,B,fine=fine) for alt,net in enumerate(nets) for up in (False,True)]
        z=bound(cases)
        for L in DAYS:
            lo,hi,ml,mh=[z[i,L][0] for i in range(4)]
            assert lo<=hi and ml<=mh
            ans=oracle[L]
            row=dict(L=L,B=B,c=(45*L+271)//272,fa_l=lo/M,fa_u=hi/M,miss_l=ml/M,miss_u=mh/M,lower=(lo+ml)/(2*M),upper=(hi+mh)/(2*M),
                     A_low=ans['lo'],A_high=ans['hi'],B_oracle=ans['halfhi'],
                     width=(hi+mh-lo-ml)/(2*M),n_controls=len(cases[1][-1]),a_controls=len(cases[3][-1]),
                     left_min=min(z[i,L][1]/M for i in range(4)),right_max=max(z[i,L][2]/M for i in range(4)))
            print(row);records.append(row)
        write('clock_cost.csv',records)
        if max(hi,mh)*100000<25923*M:break
    last=[v for v in records if v['L']==1024]
    u=min(v['upper'] for v in last)
    l=max(v['lower'] for v in last)
    both=max(min(v['fa_u'] for v in last),min(v['miss_u'] for v in last))
    assert l<=u and u<1
    out=dict(worst_low=l,worst_high=u,both=both,average_pass=u<.27923,individual_pass=both<.27923,
          stages=len(last),label='Worst-case risk for the prespecified linear score, not the optimum.')
    (OUT/'clock_cost.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
if __name__=='__main__':main()

