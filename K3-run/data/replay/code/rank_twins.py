"""Exact finite controls for rank marginals and comparison probabilities.
G6/G7 outcomes play no role. Enumerate complete launch laws before comparing expectations."""
from fractions import Fraction as F
from itertools import combinations,product
import math,json
from pathlib import Path
def calc(m,modes):
    p=2*m
    edges=list(combinations(range(p),2))
    cmp=[0]*len(edges);h=[[0]*p for _ in range(p)];w=0;v=0
    for bits,r in modes:
        assert type(r) is F and r>=0
        w+=r
        u=[2*m-1-i if t else i for i,t in enumerate(bits)]
        x=u+[2*m-1-t for t in u]
        assert sorted(x)==list(range(p))
        for i,z in enumerate(x):h[i][z]+=r
        for a,(i,j) in enumerate(edges):cmp[a]+=r*(x[i]>x[j])
        # Four times the variance of the sum of scores in the first cell.
        v+=r*F((2*sum(u)-m*(2*m-1))**2,p*p)
    assert w==1 and all(q==F(1,2) for q in cmp)
    assert all(sum(z)==1 and all(q in (0,F(1,2)) for q in z) for z in h)
    d=sum(2*q*(1-q) for q, (i,j) in zip(cmp,edges) if i<m<=j)/p
    return h,cmp,d,v
def main():
    rows=[]
    for m in range(2,11):
        independent=[(u,F(1,2**m)) for u in product((0,1),repeat=m)]
        global_bit=[([t]*m,F(1,2)) for t in (0,1)]
        h,c,j,v=calc(m,independent)
        hh,cc,jj,vv=calc(m,global_bit)
        assert h==hh and c==cc and j==jj==F(m,4)
        assert vv/j==m and v/j==F(4*m*m-1,3*m*m)
        assert vv/v==F(3*m**3,4*m*m-1)
        rows.append(dict(m=m,pairs=len(c),ranks=len(h)**2,D=str(j),local_W=str(v),
                         common_W=str(vv),local_Xi=str(v/j),common_Xi=str(vv/j),factor=str(vv/v)))
    data=dict(description='deterministic, separate model. Every comparison is fair. Rank is one-based in the paper.',
              sizes=rows,count=sum(x['pairs'] for x in rows),entries=sum(x['ranks'] for x in rows))
    path=Path('checks/rank_twins.json');path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(data,indent=1)+'\n')
    print(data["count"],data["entries"],rows[-1])
if __name__=='__main__':main()

