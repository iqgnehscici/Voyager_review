"""Exact finite checks of the martingale, painting, and ordering examples.
No trajectory input. All equalities in this file use rational arithmetic.
"""
from fractions import Fraction as F
from itertools import permutations,product,combinations
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import math,json
def zeros(n):return [[F(0) for _ in range(n)] for _ in range(n)]
def matrix(m):return [[str(x) for x in row] for row in m]
def area(M):
    from itertools import permutations
    # exact determinant of a small matrix
    d=len(M)
    return sum((-1)**sum(i>j for i,j in combinations(p,2))*math.prod(M[i][a] for i,a in enumerate(p)) for p in permutations(range(d)))
def increments(gates,N):
    def advance(s,g):
        p={k:g[(j+1)%len(g)] for j,k in enumerate(g)}
        return tuple(p.get(i,i) for i in s)
    @lru_cache(None)
    def query(m,s):
        if m==len(gates):return [int(i==j) for i,j in enumerate(s)]
        g,p=gates[m]
        a=query(m+1,s);b=query(m+1,advance(s,g))
        return [(1-p)*v+p*w for v,w in zip(a,b)]
    pos=tuple(range(N)); av=query(0,pos)
    V=zeros(N);C=zeros(N)
    depth=[];prob=F(0)
    # Forward tree. Compare terminal covariances with accumulated prediction jumps.
    def dfs(m,s,weight):
        nonlocal prob
        x=query(m,s)
        if m==len(gates):
            prob+=weight
            for i,j in product(range(N),repeat=2):V[i][j]+=weight*(x[i]-av[i])*(x[j]-av[j])
            return
        g,p=gates[m]
        for y,u in [(s,1-p),(advance(s,g),p)]:
            a=[w-v for v,w in zip(x,query(m+1,y))]
            assert all(not val or s[i] in g for i,val in enumerate(a))
            depth.append(sum(z!=0 for z in a))
            for i,j in product(range(N),repeat=2):C[i][j]+=u*weight*a[i]*a[j]
            dfs(m+1,y,u*weight)
    dfs(0,pos,F(1))
    assert V==C and prob==1
    r=max(len(g) for g,p in gates)
    D=[[(r*V[i][i] if i==j else 0)-V[i][j] for j in range(N)] for i in range(N)]
    piv=[]
    for n in range(1,N+1):
        for b in combinations(range(N),n):piv.append(area([[D[i][j] for i in b] for j in b]))
    assert min(piv)>=0
    return dict(mean=[str(y) for y in av],cov=matrix(V),support_limit=r,max_observed=max(depth),
                binary_gates=len(gates),paths=2**len(gates),minor_count=len(piv),least_minor=str(min(piv)))
def triple():
    P=[tuple(p) for p in permutations(range(3))]
    def even(p):return sum(i>j for i,j in combinations(p,2))%2==0
    def fixed(p):return sum(i==j for i,j in enumerate(p))
    q=F(1,4)
    labels=("even","odd","swaps","turns")
    laws={}
    for key in labels:
        vals=[]
        for p in P:
            if key in ('even','odd'):x=F(1,3) if even(p)==(key=='even') else F(0)
            elif key=='turns':x=(1+2*q)/3 if fixed(p)==3 else ((1-q)/3 if even(p) else F(0))
            elif key=='swaps':x=(1+2*(fixed(p)-1)*q+(1 if even(p) else -1)*q**2)/6
            vals.append(x)
        assert min(vals)>=0 and sum(vals)==1
        laws[key]=vals
    for mask in product((0,1),repeat=3):
        hist=[]
        for key in labels:
            a=defaultdict(F)
            for p,u in zip(P,laws[key]):a[tuple(mask[i] for i in p)]+=u
            hist.append(a)
        assert hist[0]==hist[1] and hist[2]==hist[3]
    def pair(law):
        mass=defaultdict(F)
        for p,z in zip(P,law):mass[tuple(int(i==j) for i,j in enumerate(p))]+=z
        S=F();B=defaultdict(F)
        avg=sum(sum(p)*a for p,a in mass.items())
        for (p,a),(q,b) in product(mass.items(),repeat=2):
            u=sum(p)-sum(q)
            S+=a*b*sum(x!=y for x,y in zip(p,q)); B[u*abs(u)]+=a*b
        V=sum((sum(p)-avg)**2*a for p,a in mass.items())
        assert sum(abs(x)*a for x,a in B.items())==2*V
        
        # Independent cells. Calculate E D exactly by signed square convolution.
        den=math.lcm(*[v.denominator for v in B.values()])
        w={x:int(a*den) for x,a in B.items() if a}
        steps=64
        arr={0:1}
        for _ in range(steps):
            m=defaultdict(int)
            for x,a in arr.items():
                for y,b in w.items():m[x+y]+=a*b
            arr=m
        assert sum(arr.values())==den**steps
        delta=(V-F(sum(abs(x)*a for x,a in arr.items()),2*steps*den**steps))/S
        return dict(S=str(S),variance=str(V),ratio_limit=str(V/S),delta64=float(delta))
    result={key:pair(v) for key,v in laws.items()}
    eta=.001
    result['connected']={'eta':eta,'turn_lower':(2.25-4.5/math.sqrt(128)-36*eta)/(1.5+12*eta),
                         'swap_upper':(21/16+36*eta)/(1.5-12*eta)}
    assert result['connected']['turn_lower']>1.2 and result['connected']['swap_upper']<.91
    return result
def gate_clock():
    p=[F(19,20),F(11,20)];q=[F(9,10),F(3,5)]
    def terms(a,b):
        res=F(0);S=F(0)
        def wt(l,r):
            return math.prod(y if x else 1-y for x,y in zip(r,l))
        for u,v in product(product([0,1],repeat=2),repeat=2):
            z=wt(a,u)*wt(b,v)
            res+=z*max(sum(u)-sum(v),0)**2
            S+=z*sum(i!=j for i,j in zip(u,v))
        return res,S
    vals=[terms(a,b) for a,b in [(p,p),(q,q),(p,q),(q,p)]]
    num=(vals[0][0]+vals[1][0]+2*vals[2][0])/4
    den=sum(s for t,s in vals)/4
    assert 2*num/den==F(507,502)
    return dict(orientation=[str(a) for a,b in vals],num=str(num),den=str(den),delta=str(2*num/den))
def marks():
    v=[];count=0
    for n in range(1,8):
        masks=list(product([-1,1],repeat=n))
        zero=[g for g in masks if abs(sum(g))<=1]
        for a in range(n+1):
            for b in range(n-a+1):
                s=[1]*a+[-1]*b+[0]*(n-a-b)
                obs=lambda g:sum(x*y for x,y in zip(g,s))**2
                y=[obs(g) for g in masks]
                t=a+b
                assert sum(y)==t*len(y)
                assert sum((u-t)**2 for u in y)==2*t*(t-1)*len(y)
                m=n+n%2
                y=[F((m-1)*obs(g)+sum(s)**2,m) for g in zero]
                assert sum(y)==t*len(y)
                if (n,a,b)==(4,2,2):
                    v=[2*t*(t-1),int(sum((u-t)**2 for u in y)/len(zero))]
                count+=1
    assert v==[24,32]
    return dict(exchangeable_cases=count,variance_example=v)
if __name__=='__main__':
    inputs=[(0,1),(1,2),(3,0),(1,3),(0,1),(2,3),(1,2)]
    tests=[increments([(g,F(i+1,i+3)) for i,g in enumerate(t)],4) for t in
            (inputs,inputs[:3]+[(0,1,2)]+inputs[3:])]
    y=dict(trees=tests,triple=triple(),masks=marks(),ordering=gate_clock())
    Path('checks/gates.json').write_text(json.dumps(y,indent=1)+'\n')
    print(y['triple']);print(y['ordering']);print(y['masks'])
