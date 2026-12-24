"""Integer cross-check for Sec. S12.2 of the spatial supplement (Python only).

Enumerate all full trajectories by counts of event sequences ending in each
permutation. Do not use a lifted generator, matrix exponential, simulated
sample, saved table, eigenbasis or other project modules. The only clock
parameters are 4/5 (fixed lag or exponential mean) and unit event rates.
All decisions, ceilings and printed enclosures use exact integer arithmetic.
"""
import csv
from fractions import Fraction as Q
from itertools import permutations
import math
import sys

S=tuple(range(6))
states=list(permutations(S))    # At site i, which initial occupant is present?
ids={v:i for i,v in enumerate(states)}
hosts=[
    ('split','01 13 02 23 12 14 24 25','31 20 45'),
    ('cross','01 05 02 03 12 25 24','05 23 41')
]


def transfer(p,cycle):
    v=list(p)
    for i,j in zip(cycle,cycle[1:]+cycle[:1]):
        v[j]=p[i]
    return ids[tuple(v)]


def distribution(edges,substituted,mode):
    # At count k each of rate**k sequences has equal probability.
    moves=edges.split()
    if substituted:
        moves=[e for e in moves if e not in ('01','02','12')]+['012','021']
    rate=len(moves)
    tables=[[transfer(p,list(map(int,e))) for p in states] for e in moves]
    ways=[int(p==S) for p in states]
    total=ways.copy()
    fixed=(mode=='fixed')
    M=80 if fixed else 600
    for k in range(1,M+1):
        after=[0]*len(states)
        for destinations in tables:
            for i,c in zip(destinations,ways):
                after[i]+=c
        ways=after
        if sum(ways)!=rate**k:
            raise ArithmeticError('lost or duplicated paths')
        # Unnormalized probability of a particular event sequence:
        # fixed (4/5)^k/k! or exponential (4/(5+4*rate))^k.
        # Clear the common denominator before adding each new term.
        d=5*k if fixed else 5+4*rate
        total=[d*c+(v<<(2*k)) for c,v in zip(total,ways)]
    if fixed:
        x=Q(4*rate,5)
        # Drop the factor exp(-x)<=1. Ratios after first omitted term decrease.
        tail=x**(M+1)/math.factorial(M+1)/(1-x/(M+2))
    else:
        tail=Q(4*rate,5+4*rate)**(M+1)
    if not 0<tail<Q(1,10**35):
        raise ArithmeticError('tail target missed')
    return total, sum(total), tail


def scores(p,groups):
    # Return R and squared skew current C in eighths. All cells have size 1 or 2.
    k=len(groups.split())
    cell={int(x):a for a,g in enumerate(groups.split()) for x in g}
    d=6//k
    f=[[0]*k for _ in range(k)]
    for i,a in enumerate(p):
        f[cell[i]][cell[a]]+=1
    return (sum(f[i][i] for i in range(k))*(8//d),
            sum((f[i][j]-f[j][i])**2 for i in range(k) for j in range(i))*(8//(d*d)))


def moments(dist,values):
    # The exact conditional (count<=M) expectation differs from the true one
    # by at most abs(range)*P(count>M). Apply this also to the square.
    totals,z,tail=dist
    def bound(v,den):
        val=Q(sum(a*b for a,b in zip(totals,v)),z*den)
        error=Q(max(v)-min(v),den)*tail
        return val-error,val+error
    mean=bound(values,8)
    raw=bound([a*a for a in values],64)
    u,v=mean
    low=0 if u<=0<=v else min(u*u,v*v)
    return mean,(raw[0]-max(u*u,v*v),raw[1]-low)


def diff(a,b):
    return a[0]-b[1],a[1]-b[0]


def show(x,up):
    digits=26
    m=(-math.floor(-x*10**digits) if up else math.floor(x*10**digits))
    i,f=divmod(abs(m),10**digits)
    return ('-' if m<0 else '')+str(i)+'.'+str(f).zfill(digits)


def emit(out,name,mode,target,iv,n=''):
    if not 0<=iv[1]-iv[0]<Q(1,10**24):
        raise ArithmeticError('unexpected width')
    out.writerow([name,mode,target,show(iv[0],False),show(iv[1],True),n])


def main():
    out=csv.writer(sys.stdout)
    out.writerow(['host','clock','quantity','lower','upper','ceiling_releases_per_used_arm'])
    for name,edges,Qview in hosts:
        views=[list(zip(*(scores(p,g) for p in states))) for g in ('01 23 45',Qview,'0 1 2 3 4 5')]
        for mode in ('fixed','exponential'):
            base,alt=[distribution(edges,sw,mode) for sw in (False,True)]
            refP=moments(base,views[0][1])[0]
            refQ=moments(base,views[1][1])[0]
            if max(refP[0],refQ[0])>min(refP[1],refQ[1]):
                raise ArithmeticError('reference current symmetry')
            for tag,(R,C) in zip(('P','Q','all'),views):
                e0,v0=moments(base,R)
                e1,v1=moments(alt,R)
                val=diff(v1,v0)
                cur=diff(moments(alt,C)[0],moments(base,C)[0])
                if max(e0[0],e1[0])>min(e0[1],e1[1]) or max(val[0],cur[0])>min(val[1],cur[1]):
                    raise ArithmeticError('mean or current identity')
                negative=(mode=='fixed' and tag=='P')
                if not (val[1]<0 if negative else val[0]>0):
                    raise ArithmeticError('sign failed')
                emit(out,name,mode,'excess_'+tag,val)
            if mode!='fixed':
                continue
            P,R=views[0][1],views[1][1]
            for test in ('paired','sign'):
                if test=='paired':
                    mu,V=moments(alt,[b-a for a,b in zip(P,R)])
                else:
                    # Independent matched control. The reference has equal means in P,Q.
                    if any((a+b)%2 for a,b in zip(P,R)):
                        raise ArithmeticError('half-integer current')
                    ctrl,W=moments(base,[(a+b)//2 for a,b in zip(P,R)])
                    a,B=moments(alt,P)
                    mu,V=diff(a,ctrl),(B[0]+W[0],B[1]+W[1])
                l,h=sorted((mu[0]**2,mu[1]**2))
                if mu[0]*mu[1]<=0 or V[0]<=0:
                    raise ArithmeticError('score unresolved')
                plan=25*V[0]/h,25*V[1]/l
                n=math.ceil(plan[0])
                if n!=math.ceil(plan[1]):
                    raise ArithmeticError('ceiling unresolved')
                emit(out,name,mode,'25V/delta^2_'+test,plan,n)


if __name__=='__main__':
    main()
