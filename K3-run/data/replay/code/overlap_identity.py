"""Exact check of the post-G9 mathematical example only. Reads no trajectory files."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
import csv
from pathlib import Path

def moment(n,q,cells):
    # Invert the permutation on restricted observations directly.
    p=[2,1,0,4,3,6,5,8,7]
    obs=[]
    for i,j in combinations(range(9),2):
        if p[i]>p[j] and cells[i]!=cells[j]:
            d=[(x==cells[i])-(x==cells[j]) for x in 'ABCD']
            obs.append((2**i+2**j,d))
    assert len(obs)==3
    def prob(u):
        return F(comb(q,u),comb(n,u))
    weights={}
    for m,v in obs:
        for k,u in obs:
            dot=sum(x*y for x,y in zip(v,u))
            if dot:
                weights[m|k]=weights.get(m|k,0)+F(dot,1)/prob((m|k).bit_count())
    avg=var=0
    for mask in range(512):
        r=q-mask.bit_count()
        if r<0 or r>n-9:continue
        count=comb(n-9,r)
        val=sum(c for s,c in weights.items() if mask&s==s)
        avg+=count*val;var+=count*(val-2)**2
    assert avg==2*comb(n,q)
    return var/comb(n,q)

def closed(n,q,s):
    p=lambda j:F(comb(q,j),comb(n,j))
    v=16/p(s)-24/p(2)+8*p(s)/p(2)**2
    v+=4/p(2)-4
    v+=16*(p(4)/p(2)**2-p(s+2)/p(s)/p(2))
    return v

def main():
    out=Path('results/overlap')
    out.mkdir(parents=True,exist_ok=True)
    with (out/'rational.csv').open('w',newline='') as w:
        f=csv.writer(w,lineterminator='\n');f.writerow(['N','q','var3','var4','ratio'])
        for n in [44,64,256,1024,16384]:
            for q in sorted(set([4,5,7,16,n//2,n-1,n])):
                a=moment(n,q,'ABAAABBCD');b=moment(n,q,'AAAABBACD')
                assert a==closed(n,q,3) and b==closed(n,q,4)
                f.writerow([n,q,a,b,b/a if a else 'NA'])
                if q==4:print(n,q,float(b/a),float((n-3)/(q-3)))
if __name__=='__main__':main()
