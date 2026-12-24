"""T24. Integer check of all small overlapping detectors, without symmetry shortcuts.
Every decision comparison uses Z[sqrt(3)] or exact rationals. Decimal is display only.
"""
from restore_exact import (it,math,np,F,Path,add,scale,fact,pulse,rows,signed,
                            lawkernel,flow,pos,values)
from decimal import Decimal,localcontext
from functools import lru_cache
from math import comb
from collections import Counter
import csv,json,sys
O=Path("results/singular")
O.mkdir(exist_ok=True,parents=True)
def all_overlap(n):
    for t in it.product(range(n+1),repeat=4):
        m=rows(t,n)
        if min(min(r) for r in m)>=0:yield m
def matkey(a):
    return '|'.join(''.join(map(str,r)) for r in a)
def cof(x):
    return np.array([[x[(i+1)%3,(j+1)%3]*x[(i+2)%3,(j+2)%3]-
                      x[(i+2)%3,(j+1)%3]*x[(i+1)%3,(j+2)%3] for j in range(3)]
                     for i in range(3)],dtype=object)
def formulas(Oc,n):
    M=np.array([[F(m,n) for m in row] for row in Oc],dtype=object)
    C=cof(M)
    det=C[0]@M[0]
    pi=np.eye(3,dtype=int)-F(1,3)
    D=pi@C@pi
    R=[np.diag(x)-np.outer(x,x) for x in M.T]
    tau=sum(q@r@q for q,r in zip(D.T,R))
    a=sum(np.trace(x)*np.trace(y)-np.trace(x@y) for x,y in it.combinations(R,2))
    kappa=det**2-tau/(n-1)+a/(3*(n-1)**2)
    if det==0:
        b=M-F(1,3)
        simple=(F(2,9)-F(2*n-1,6)*sum((b**2).flat)-(n-F(2,3))*sum((b**3).flat))/(n-1)**2
    else:simple=None
    return det,kappa,simple
def reduced(raw,den):
    return tuple(F(t,den) for t in raw)
def mul(m,f):return tuple(t*f for t in m)
def evaluate(h):
    with localcontext() as ctx:
        ctx.prec=125
        a,b=h
        return float(Decimal(a.numerator)/a.denominator +
                     Decimal(3).sqrt()*Decimal(b.numerator)/b.denominator)
def moments(d,n,den):
    masses=[(0,0)]*3
    for xy,wt in d.items():
        det=values(xy,n)[0]  # n det Z
        for k,s in enumerate((1,det,det**2)):
            masses[k]=add(masses[k],scale(wt,s))
    return [reduced(x,den*n**j) for j,x in enumerate(masses)]
@lru_cache(None)
def listweights(x,n):
    a=[t for u in rows(x,n) for t in u]
    l=[]
    active=[i for i,t in enumerate(a) if t]
    for k in range(1,5):
        z=[]
        for r in it.combinations_with_replacement(active,k):
            c=Counter(r)
            w=math.prod(comb(a[i],d) for i,d in c.items())
            if w:z.append((sum(1<<(3*i) for i in r),w))
        assert sum(w for i,w in z)==comb(3*n,k)
        l.append(z)
    return l
def samplelaw(d,n,den):
    out=[{} for _ in range(4)]
    for xy,(a,b) in d.items():
        if not a and not b:continue
        for target,spec in zip(out,listweights(xy,n)):
            for i,w in spec:
                u,v=target.get(i,(0,0));target[i]=(u+w*a,v+w*b)
    ans={}
    for k,v in enumerate(out,1):
        m=(0,0);mass=(0,0)
        for x in v.values():
            mass=add(mass,x)
            m=add(m,x if pos(x) else scale(x,-1))
        assert mass==(0,0)
        z=reduced(m,2*den*comb(3*n,k))
        ans.update({f'TV{k}':evaluate(z),f'exact{k}':str(z[0])+';'+str(z[1])})
    return ans
def selected(n):
    U=np.full((3,3),n//3)
    out=[U,np.eye(3,dtype=int)*n,U+np.array([[1,-1,0],[-1,1,0],[0,0,0]]),
           U+np.array([[1,-1,0],[0,1,-1],[-1,0,1]])]
    if n==6:out.append(np.array([[6,0,0],[0,3,3],[0,3,3]]))
    return [tuple(tuple(r) for r in x.tolist()) for x in out]
def process(n,g,cases,tab):
    ref,den=pulse(n,0);alt,d2=pulse(n,g);assert d2==den
    raw=signed(alt,ref)
    z0,Z0,D0=moments(raw,n,den)
    assert z0==(0,0) and evaluate(D0)>0
    out=[]
    for m in cases:
        lawkernel.cache_clear()
        # m is new by old. The integer convolution takes a row per old cell.
        f=flow(raw,n,tuple(zip(*m)))
        zero,Z,D=moments(f,n,den*fact(n)**3)
        det,v,closed=formulas(m,n)
        rec=samplelaw(f,n,den*fact(n)**3)
        eq=[rec[f'exact{k}']=='0;0' for k in range(1,5)]
        cross=0.
        if n<=6 and g==1 and all(x==n//3 for r in m for x in r):
            cross=max(abs(tab[n,k]-rec[f'TV{k}']) for k in range(1,5))
        ok=(zero==(0,0) and Z==mul(Z0,det) and D==mul(D0,v)
            and ((det and eq==[True,False,False,False])
              or (det==0 and closed==v and v and eq==[True,True,True,False]))
            and cross<1e-14)
        out.append(dict(n=n,g=g,matrix=matkey(m),rank=(2 if det else 1 if len(set(it.chain(*m)))>1 else 0),
           det=str(det),kappa=str(v),multiplier=float(v),area=evaluate(Z),square=evaluate(D),
           mass_exact=zero==(0,0),area_exact=Z==mul(Z0,det),square_exact=D==mul(D0,v),
           simplified_exact=closed==v if closed is not None else '',
           check22=cross,**rec,ok=bool(ok)))
    return out
def main():
    reg=list(csv.DictReader(open("results/flow/marked.csv")))
    tab={(int(s['n']),int(s['k'])):float(s['postTV']) for s in reg if int(s['h'])==1}
    data=[];summary=[]
    for n,g in [(3,1),(6,1),(3,.5),(6,.5),(9,.5)]:
        cases=list(all_overlap(n)) if g==1 else selected(n)
        t=process(n,g,cases,tab);data+=t
        r=dict(n=n,g=g,total=len(t),violations=sum(not z['ok'] for z in t))
        if g==1:assert len(t)=={3:55,6:406}[n]
        for tag,condition in [('singular',lambda e:e['rank']<2),('full',lambda e:e['rank']==2)]:
            x=[v for v in t if condition(v)]
            r[tag]=dict(count=len(x),positive=sum(v['multiplier']>0 for v in x),
                   negative=sum(v['multiplier']<0 for v in x),zero=sum(v['multiplier']==0 for v in x),
                   minabs=str(min(abs(F(v['kappa'])) for v in x)),minTV4=min(v['TV4'] for v in x),
                   least4=min(x,key=lambda v:v['TV4'])['matrix'])
        summary.append(r)
        print(r,flush=True)
        with (O/'all.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(t[0]),lineterminator='\n');w.writeheader();w.writerows(data)
        (O/'check.json').write_text(json.dumps(summary,indent=2)+'\n')
    assert not any(s['violations'] for s in summary)
if __name__=='__main__':main()
