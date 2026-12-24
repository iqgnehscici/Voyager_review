"""T29. Probability comparison on unordered 4- and 5-carrier samples.
All signed masses are formed in Q(sqrt(3)) before evaluating distances.
Use two independent conversions from factorial moments at m=1.
"""
from math import comb,prod,lcm
from fractions import Fraction as F
from decimal import Decimal as D,getcontext
from functools import lru_cache
import csv,json
from tuned_moments import (tile,transform,terms,idx,rows,matmul,mult,mon,newton,
                           BASE,scalar,fall)
from restore_exact import pos

getcontext().prec=120
rt=D(3).sqrt()
A=D(2).sqrt()*(1-1/rt)/18
def evalab(a,b):return D(a)+rt*D(b)
def vectors(k,d=9):
    if d==1:
        yield (k,)
        return
    for x in range(k+1):
        for a in vectors(k-x,d-1):
            yield (x,)+a
obs={k:list(vectors(k)) for k in (3,4,5)}
def grids(n):
    # Centered interpolation. At a node t the carrier category counts sum to 3n.
    nodes=[sum(rows(tuple(x+n//3 for x in t),n),()) for t in terms]
    assert min(map(min,nodes))>=5
    return {k:[[mon([v for i,v in enumerate(c) if v],
                     [l[i] for i,v in enumerate(c) if v]) for l in nodes] for c in obs[k]] for k in obs}
def basis(n):
    # Independent direct multiplication in the four free uncentered binomial variables.
    zero=(0,)*4
    free=sum(rows(zero,n),())
    mat=[sum(rows(tuple(int(i==j) for i in range(4)),n),()) for j in range(4)]
    @lru_cache(None)
    def pol(c):
        if not any(c):return {zero:1}
        i=next(i for i,v in enumerate(c) if v)
        prev=pol(c[:i]+(c[i]-1,)+c[i+1:])
        diff=[z[i]-free[i] for z in mat]
        nums={}
        for a,w in prev.items():
            # t binom(t,r)=r binom(t,r)+(r+1) binom(t,r+1)
            nums[a]=nums.get(a,0)+w*(free[i]-c[i]+1+scalar(a,diff))
            for j,v in enumerate(diff):
                if not v:continue
                b=a[:j]+(a[j]+1,)+a[j+1:]
                nums[b]=nums.get(b,0)+w*v*b[j]
        assert all(w%c[i]==0 for w in nums.values())
        return {b:w//c[i] for b,w in nums.items() if w}
    return {k:[[(idx[a],w) for a,w in pol(c).items()] for c in obs[k]] for k in obs}
def law(n,coeff,tden,grid,orth,r):
    raw,d=tile(n,2*r)
    scale=lcm(*(x.denominator for arr in raw for x in arr))
    terms2=[]
    inv=[mon(t,[-n//3]*4) for t in terms]
    for arr in raw:
        factorial=matmul(coeff,[int(x*scale) for x in arr])
        v=newton(mult(factorial,inv))
        rr={k:matmul(A0,v) for k,A0 in grid.items()}
        if orth:
            for k in rr:
                assert rr[k]==[sum(w*factorial[i] for i,w in p) for p in orth[k]]
        terms2.append(rr)
    law={}
    for k,cs in obs.items():
        den=d*tden*scale*comb(3*n,k)
        pr=dict(zip(cs,zip(*(a[k] for a in terms2))))
        assert (den,0)==tuple(map(sum,zip(*pr.values())))
        assert all(pos(u) for u in pr.values())
        law[k]=(pr,den)
    # Verify all marginal laws by a single random removal.
    for k in (5,4):
        v={c:[0,0] for c in obs[k-1]}
        for c,(a,b) in law[k][0].items():
            for i,t in enumerate(c):
                if t:
                    g=v[c[:i]+(t-1,)+c[i+1:]]
                    g[0]+=a*t; g[1]+=b*t
        p,z=law[k-1]
        for c,(a,b) in v.items():
            assert all(x*z==y*(k*law[k][1]) for x,y in zip((a,b),p[c]))
    return law
def metrics(first,second,k):
    p,z=first[k];q,v=second[k]
    tv=h=chi=D(0)
    for c,(a,b) in p.items():
        u,w=q[c]
        da,db=u*z-a*v,w*z-b*v
        if k==3: assert da==db==0
        d=evalab(da,db)/(v*z)
        x=evalab(a,b)/z
        y=evalab(u,w)/v
        assert x>0 and y>0
        h+=(d/(x.sqrt()+y.sqrt()))**2/2
        tv+=abs(d)/2
        chi+=d*d/x
    return h,tv,chi
def collect():
    for m in [1,2,4,16,64,256]:
        for fine in [True,False]:
            n=54*m**2+(3*m if fine else 0)
            mat,d=transform(n,m)
            grid=grids(n)
            independent=basis(n) if m==1 else None
            common=n,mat,d,grid,independent
            p=law(*common,F(0))
            for rate,r in (('1/n',F(1,n)),('1/2',F(1,2)),('1',F(1))):
                q=law(*common,r)
                assert metrics(p,q,3)==(0,0,0)
                h4,t4,c4=metrics(p,q,4)
                h5,t5,c5=metrics(p,q,5)
                R=D(r.numerator)/r.denominator
                C=D(16)/(243*n**6) if fine else D(2)/(81*n**5)
                b=R**2+R*(1-R)/n
                N=3*n
                a=C*b*b
                f=40*A*A*R*R/n**6
                i4=a*fall(4,4)/fall(N,4)
                i5=5*i4+f*fall(5,5)/fall(N,5)
                rr=h5/h4
                v=rr/n if fine and rate=='1/n' else rr
                target=(D(25)/16*(1-1/rt)**2 if fine else 5+675*A*A) if rate=='1/n' else D(5)
                y=dict(m=m,series='tuned' if fine else 'offset',n=n,rho=rate,H4=h4,H5=h5,
                       TV4=t4,TV5=t5,chi4=c4,chi5=c5,I4=i4,I5=i5,ratio=rr,
                       normalized=v,target=target,error4=abs(8*h4/i4-1),error5=abs(8*h5/i5-1),
                       error_ratio=abs(v/target-1))
                yield {k:float(u) if isinstance(u,D) else u for k,u in y.items()}
            print('verified',m,n)
def main():
    BASE.mkdir(exist_ok=True,parents=True)
    tab=list(collect())
    with (BASE/'marks.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=tab[0],lineterminator='\n')
        wr.writeheader();wr.writerows(tab)
    z=[x for x in tab if x['m']==256]
    tests=[x[f] for x in z for f in ('error4','error5','error_ratio')]
    rep=dict(total=len(tab),categories={k:len(v) for k,v in obs.items()},
             max_error=max(tests),within=sum(x<.02 for x in tests),tested=len(tests),
             largest_m=z,precision=getcontext().prec)
    (BASE/'marks.json').write_text(json.dumps(rep,indent=2)+'\n')
    print(rep['max_error'],rep['within'],rep['tested'])
if __name__=='__main__':main()

