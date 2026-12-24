"""Deterministic geometry factors. With --starts reads only initial cells and species. No endpoints."""
import sys, json, csv, itertools
import numpy as np
from pathlib import Path
from fractions import Fraction as F
import rank_analysis as r
import rank_cross as c
def kin(k):
    return 1+max(F(1,k-1),F(5*k-3,3*(k-1)**2))
def constants(species,cells,d):
    k=len(species)
    h=[np.bincount(cells[species==j],minlength=d**3) for j in sorted(np.unique(species))]
    l=[F(c.star(row),c.H) for row in h]
    assert min(l)>0
    M=max(sum(F(int(row[b]),1)/a for row,a in zip(h,l)) for b in range(d**3))
    q=max(sum(F(int(row[b]),int(sum(row)))/a for row,a in zip(h,l)) for b in range(d**3))
    A=kin(k)/(1-F(1,k-1))
    Q=2*kin(k-1)*q
    return dict(M=str(M),Bball=str(A+Q),M_f=float(M),A=float(A),Q=float(Q),Bball_f=float(A+Q),
                lamA=float(l[0]),lamB=float(l[1]))
def geometries(t,starts):
    if starts:
        for k in np.arange(16)*25+19:
            with np.load(f'data/starts/T{t}_{k}.npz',allow_pickle=False) as x:
                p=x['x'].astype(float);L=float(x['box'][0])
                cells=np.ravel_multi_index(np.floor(8*(p%L)/L).astype(int).T,(8,)*3)
                yield int(k),x['types'].astype(int),cells
    else:
        with np.load(r.OUT/f"T{t}.npz",allow_pickle=False) as z:
            for k,h,s in zip(z['id'],z['species'],z['cells8']):yield int(k),h,s
def sharp():
    from math import comb
    passed=0
    for B,m,a,d in itertools.product([2,3,7],[2,4,8,12],[1,2,3,4,6],range(11)):
        if m<=a or m%a:continue
        t=F(d,10)
        # r=t^2, two conditional independent-group probabilities.
        first=[];second=[];comp=[]
        for p in ((1+t)/2,(1-t)/2):
            prob=[comb(m//a,j)*p**j*(1-p)**(m//a-j) for j in range(m//a+1)]
            assert sum(prob)==1
            first.append(sum(j*w for j,w in enumerate(prob)))
            second.append(sum(j*j*w for j,w in enumerate(prob)))
            comp.append(p)
        var=sum(second)/2-(sum(first)/2)**2
        between=sum(x*x for x in first)/2-(sum(first)/2)**2
        out=a*a*var*F(B-1,B)
        J=F((B-1)*m*m,B*m)*(sum(comp)/2)*(1-sum(comp)/2)
        xi=out/J
        assert xi==a+(m-a)*t*t and between/var==(1-a/xi)/(1-F(a,m))
        passed+=1
    return passed
def main():
    rows=[];summary={}
    for t in r.STATES:
        for k,s,g in geometries(t,'--starts' in sys.argv):
            for d in [2,4,8]:
                rows.append(dict(T=t,id=k,d=d,**constants(s,r.grid(g,d),d)))
        for d in [2,4,8]:
            q=[x for x in rows if x['T']==t and x['d']==d]
            mc=max(F(x['M']) for x in q)
            kb=max(F(x['Bball']) for x in q)
            assert len(q)==16
            def ceil6(z):return -((-z.numerator*10**6)//z.denominator)/10**6
            summary[t+'_'+str(d)]=dict(M=str(mc),Bball=str(kb),M_up=ceil6(mc),Bball_up=ceil6(kb),
                                 below_two=kb<2,lambda_max=max(max(x['lamA'],x['lamB']) for x in q))
    summary['matched_envelopes']=sharp()
    out=Path('results/crosspairs');out.mkdir(exist_ok=True,parents=True)
    with (out/'geometry.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader();w.writerows(rows)
    raw=json.dumps(summary,indent=1)+'\n'
    (out/'geometry.json').write_text(raw)
    print(raw)
if __name__=="__main__":main()

