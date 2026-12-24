"""Follow-up audit of the fixed reference-ray control. Standard library only.

No rank histograms or stored thresholds are imported from the research programs.
The two axes use the positions from dust.py. Within each angular interval compare
integer expressions. Coordinates, phases and lengths still use floating point.
"""
import argparse
import csv
from math import fsum, tau, prod
from functools import lru_cache
from itertools import groupby
from pathlib import Path
import sys
from dust import read_book, decompose, ROOT, LAGS, SERIES, CELLS


def minor(t,size):
    # sum of principal second minors of a count table, times product of cell sizes
    return (size[2]*(t[0]*t[4]-t[1]*t[3])+size[1]*(t[0]*t[8]-t[2]*t[6])
            +size[0]*(t[4]*t[8]-t[7]*t[5]))


@lru_cache(None)
def endpoint_counts(word,permutation):
    c=[0]*9
    for i,j in enumerate(permutation):
        c[3*int(word[i])+int(word[j])]+=1
    size=tuple(word.count(y) for y in '012')
    return tuple(c)+(minor(c,size),)


class Clock:
    """Maintain the sums of the integer count tables over all starts."""
    def __init__(self,angle,h):
        self.n=len(angle)-h
        self.h=h
        self.words=CELLS[len(angle[0])]
        self.sizes=[tuple(w.count(y) for y in '012') for w in self.words]
        assert prod(self.sizes[0])==prod(self.sizes[1])
        self.denom=self.n*self.n*prod(self.sizes[0])
        self.totals=[[0]*10,[0]*10]
        self.order=[sorted(range(len(r)),key=r.__getitem__) for r in angle]
        for i in range(self.n):
            self.apply(i,1)

    def apply(self,i,sign):
        a,b=self.order[i],self.order[i+self.h]
        perm=tuple(b.index(j) for j in a)
        for w,S in zip(self.words,self.totals):
            delta=endpoint_counts(w,perm)
            for k in range(10):
                S[k]+=sign*delta[k]

    def rotate(self,t,index):
        # Only intervals that start or finish at this frame are affected.
        starts=[i for i in (t,t-self.h) if 0<=i<self.n]
        for i in starts:
            self.apply(i,-1)
        order=self.order[t]
        assert order[0]==index
        order.append(order.pop(0))
        for i in starts:
            self.apply(i,1)

    def values(self):
        return tuple(self.n*S[-1]-minor(S,size) for S,size in zip(self.totals,self.sizes))


def fixed(angles,h):
    a,b=[Clock(theta,h) for theta in angles[:2]]
    assert a.denom==b.denom
    events=[(v,j,t,i) for j,theta in enumerate(angles[:2]) for t,r in enumerate(theta)
            for i,v in enumerate(r)]
    count=len({0.,tau,*[v for v,j,_,_ in events if j==0]})-1
    blocks=[]
    start=0.
    for phi,group in groupby(sorted(events),key=lambda x:x[0]):
        if phi>start:
            blocks.append((phi-start,a.values(),b.values()))
        for _,j,t,i in group:
            (a,b)[j].rotate(t,i)
        start=phi
    if start<tau:
        blocks.append((tau-start,a.values(),b.values()))
    assert abs(fsum(w for w,_,_ in blocks)-tau)<1.e-12
    den=a.denom
    strong=[]
    hits=[]
    for w,(p,q),(u,v) in blocks:
        if 200*min(-p,q)>=den:
            hits.append(w)
        if 200*min(-p-abs(u),q-abs(v))>=den:
            strong.append(w)
    return dict(intervals=count,denominator=den,sign=fsum(hits)/tau,over_outer=fsum(strong)/tau,
                Pmin=min(c[0] for _,c,_ in blocks)/den,Pmax=max(c[0] for _,c,_ in blocks)/den,
                Qmin=min(c[1] for _,c,_ in blocks)/den,Qmax=max(c[1] for _,c,_ in blocks)/den)


def compute(root):
    x,y=[read_book(f'data{i}.xlsx',root) for i in (1,2)]
    for name,first,n,F in SERIES:
        frames=[[complex(x[t,j],y[t,j]) for j in range(first,first+n)] for t in range(F)]
        eligible,angles,_=decompose(frames)
        for h in LAGS:
            yield dict(group=name,h=h,eligible=eligible,**fixed(angles,h))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=ROOT)
    parser.add_argument('--compare',type=Path,help='folder containing the original ray_main.csv')
    args=parser.parse_args()
    table=list(compute(args.root))
    out=csv.DictWriter(sys.stdout,fieldnames=list(table[0]))
    out.writeheader()
    out.writerows(table)
    for r in table:
        if (r['group'],r['h']) in [('A',120),('B',60)]:
            print(r['group'],r['h'],'intervals',r['intervals'],'sign measure',r['sign'],'control measure',r['over_outer'],file=sys.stderr)
    if args.compare:
        with (args.compare/'ray_main.csv').open() as f:
            main_rows=list(csv.DictReader(f))
        with (args.compare/'ray_rows.csv').open() as f:
            byview=list(csv.DictReader(f))
        scores=[]
        for r in table:
            def match(s):
                return s['group']==r['group'] and int(s['h'])==r['h']
            original,=[s for s in main_rows if match(s)]
            assert int(original['eligible'])==r['eligible']
            for key in ('sign','over_outer'):
                scores.append(abs(float(original[key])-r[key]))
            for side in 'PQ':
                row,=[s for s in byview if match(s) and s['axis']=='dimer' and s['view']==side]
                assert int(row['intervals'])==r['intervals']
                for end in ('min','max'):
                    scores.append(abs(float(row['ray_'+end])-r[side+end]))
        print('Comparisons',len(scores),'max discrepancy',max(scores),file=sys.stderr)
        assert len(scores)==144 and max(scores)<1.e-10


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    main()
