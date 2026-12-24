"""T36. Exact subset laws in the rational quadratic field at rho=1/d.
Thinning test uses unnormalized integers. Independent oracle for n=6 first.
"""
import itertools as it
from functools import lru_cache
from fractions import Fraction as Q
from math import comb,prod,factorial,sqrt
import csv, json
from split_law import S,contrasts,tile,rows,OUT,direct,inc,fall,times,write,certificate,a
from boundary import collapse,check_thin

# Encode paired words by counts in 9 separate 4-bit registers. Sums have total degree <=9.
def merge(A,B,L):
    Z=[{} for _ in range(L+1)]
    for i,p in enumerate(A):
        for j in range(min(len(B),L+1-i)):
            q=B[j]
            u=Z[i+j]
            for x,(e,f) in p.items():
                for y,(g,h) in q.items():
                    m=x+y;o,l=u.get(m,(0,0))
                    u[m]=o+e*g+3*f*h,l+e*h+f*g
    return Z
def pulse(n,d,L):
    I=[{0:(1,0)}]
    v=18*max(1,d)
    poly=I
    for off in range(3):
        # Subsets of the three members in a single pulse triple
        S=[{}, {}, {}, {}]
        for j in range(6):
            wt=tile(2 if j>=3 else int(j!=off),d)
            u=[1<<(4*(3*((j+(1 if j<3 else -1)*i)%3)+i)) for i in range(3)]
            for k in [1,2,3]:
                for word in it.combinations(u,k):inc(S[k],sum(word),wt)
        coeff=[{} for _ in range(L+1)]
        p=I
        for r in range(min(n//3,L)+1):
            w=comb(n//3,r)*v**(L-r)
            for k,c in enumerate(p):
                for word,(x,y) in c.items():
                    inc(coeff[k],word,(w*x,w*y))
            if r<L:p=merge(p,S,L)
        poly=merge(poly,coeff,L)
    for k,g in enumerate(poly):
        assert tuple(map(sum,zip(*g.values())))==(v**(3*L)*comb(3*n,k),0)
    return poly,v**(3*L)

@lru_cache(None)
def decode(q,size=3):
    return tuple((q>>(i*4))&15 for i in range(size))

def laws(n,d,L):
    p,den=pulse(n,d,L)
    @lru_cache(None)
    def split(z,sgn):
        counts=decode(z);k=sum(counts)
        r=n//2+sgn
        # Assign the k given sites to rows 2 or 3 using the fixed slots without replacement.
        w=fall(n,L)//fall(n,k)
        e=[]
        for t in it.product(*(range(x+1) for x in counts)):
            j=sum(t)
            q=w*fall(r,j)*fall(n-r,k-j)*prod(comb(x,y) for x,y in zip(counts,t))
            if q:
                low=(t[0]+t[1]*16+t[2]*256)
                e.append(((low<<12)+((z-low)<<24),q))
        assert sum(v for _,v in e)==fall(n,L)
        return e
    def route(k,sgn):
        q={}
        for x,(e,f) in p[k].items():
            head=x&4095
            for y,v in split(x>>12&4095,sgn):
                for z,u in split(x>>24,-sgn):
                    inc(q,head+y+z,(v*u*e,v*u*f))
        mass=den*comb(3*n,k)*fall(n,L)**2
        assert tuple(map(sum,zip(*q.values())))==(mass,0)
        for e,f in q.values():
            assert e>=0 and (f>=0 or e*e>=3*f*f) or e<0 and f>0 and e*e<=3*f*f
        ans={tuple(i for i,x in enumerate(decode(c,9)) for _ in range(x)):w for c,w in q.items() if any(w)}
        return ans,mass
    main=[None]+[route(k,1) for k in range(1,L+1)]
    minus=[None]+[route(k,-1) for k in range(1,4)]
    split.cache_clear()
    if n==6:
        v,z=direct(n,d,1)
        right={tuple(it.chain.from_iterable(rows(key,n))):w for key,w in v.items() if any(w)}
        for k in range(3*n,0,-1):
            if k<=L:
                l,yd=main[k]
                s={collapse(t):w for t,w in l.items()}
                assert all(all(a*z==b*yd for a,b in zip(s.get(t,(0,0)),right.get(t,(0,0)))) for t in s.keys()|right.keys())
            step={}
            for t,(x,y) in right.items():
                for i,j in enumerate(t):
                    if j:inc(step,t[:i]+(j-1,)+t[i+1:],(x*j,y*j))
            right=step;z*=k
    return main,minus

def pair_check(n,arm,d,shift):
    def eps(a,b):return [0,1,-1][(b-a)%3]
    def g(a,b):return Q(int(a==b))-Q(1,3)
    a0=[2,-1,-1];b0=[0,1,-1]
    e=Q(2*shift,n);rho=Q(1,d) if d else Q(0)
    law,total=arm[2]
    for t in it.combinations_with_replacement(range(9),2):
        (i,x),(j,y)=map(lambda i:divmod(i,3),t)
        V=g(i,j)+(g(i,j)-Q(a0[i]*a0[j],6)-e*e*b0[i]*b0[j]/2)/(3*(n-1))
        mass=Q(n*n,9)+Q(n,3)*V*g(x,y)+Q(n,9)*rho*e*eps(i,j)*eps(x,y)
        mass-=Q(n,3)*(i==j and x==y)
        prob=mass*(1+int(t[0]!=t[1]))/(3*n*(3*n-1))
        assert law.get(t,(0,0))==(prob*total,0)
def exact(n,d,L,ref):
    main,minus=laws(n,d,L)
    p,q=ref
    assert all(all(w==(den//9,0) for w in v.values()) and len(v)==9 for v,den in (p[1],q[1],main[1],minus[1]))
    for tol,arm in [(0,p),(d,main)]:
        pair_check(n,arm,tol,1)
    for tol,arm in [(0,q),(d,minus)]:
        pair_check(n,arm,tol,-1)
    for k in range(2,L+1):
        x,u=p[k];y,v=main[k]
        check_thin([x],u,[p[k-1][0]],p[k-1][1],k)
        check_thin([y],v,[main[k-1][0]],main[k-1][1],k)
        if k<=3:
            X,U=q[k];Y,V=minus[k]
            assert u==U and v==V
            def at(t):return [r.get(t,(0,0)) for r in [x,y,X,Y]]
            for t in x.keys()|y.keys()|X.keys()|Y.keys():
                assert all((f+l)*u==(e+g)*v for e,f,g,l in zip(*at(t)))
        assert v%u==0
        l,h,c=certificate({t:(a*(v//u),b*(v//u)) for t,(a,b) in x.items()},y,v)
        assert l>0
        term=Q(8*fall(k,2),d**2*fall(3*n,2))+Q(3*fall(k,4),4*d**4*fall(3*n,4))
        pred=term/n**2
        lo=Q(l,c);hi=Q(h,c)
        yield dict(n=n,d=d,k=k,lower=str(lo),upper=str(hi),lo=float(lo),hi=float(hi),prediction=float(pred),
                   ratio_low=float(lo/pred),ratio_high=float(hi/pred),atoms=len(y),direct=n==6)
def collect(n):
    L=min(n,9)
    ref=laws(n,0,L)
    for d in list(dict.fromkeys(contrasts(n)+([1] if n==6 else []))):
        items=list(exact(n,d,L if d==n else 4,ref if d==n else laws(n,0,4)))
        print(n,d,items[-1]['k'],items[-1]['ratio_low'],flush=True)
        yield from items
def summary():
    A=list(csv.DictReader((OUT/'split_A.csv').open()))
    B=list(csv.DictReader((OUT/'split_B.csv').open()))
    results=[]
    for n in S:
        v=next(t for t in A if int(t['n'])==int(t['d'])==n)
        b=[t for t in B if int(t['n'])==int(t['d'])==n]
        assert [int(h['k']) for h in b]==list(range(2,min(n,9)+1))
        wins=[int(t['k']) for t in b if Q(t['lower'])>Q(v['upper'])]
        losses=[int(t['k']) for t in b if Q(t['upper'])<Q(v['lower'])]
        k=wins[0] if wins and len(losses)==min(wins)-2 else None
        calc=lambda t:max(abs(1-float(t[j])) for j in ['ratio_low','ratio_high'])
        x=dict(n=n,k=k,known_below=len(losses),known_above=len(wins),scaled=k/sqrt(n) if k else None,
               limit=3*sqrt(5)*a,smallest_predicted=next((int(t['k']) for t in b if float(t['prediction'])>float(v['prediction'])),None),
               err_A=calc(v),err_B=max(map(calc,b)))
        results.append(x);print(x)
    write('split_cross.csv',results)
    res=dict(full_pass=x['err_A']<.20,sampled_pass=x['err_B']<.15,
        crossing_pass=k is not None and 5<=k<=9 and abs(x['scaled']-x['limit'])<.18,
        last=x,rows_A=len(A),rows_B=len(B),evidence='Integer-enclosed model distances, no finite decision claim.')
    (OUT/'split_decision.json').write_text(json.dumps(res,indent=2)+'\n')
    print(res)
if __name__=='__main__':
    import sys
    if '--summary' in sys.argv:summary()
    else:
        data=[]
        for n in S:
            data.extend(collect(n));write('split_B.csv',data)

