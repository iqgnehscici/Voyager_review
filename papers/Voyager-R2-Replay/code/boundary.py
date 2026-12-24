"""Direct law of 2..5 uniformly sampled paired marks using no full-table interpolation.
Sum over subsets within a tile before multiplying. Then route selected sites via
integer falling factorials. All probability numerators are in Z[sqrt(3)].
"""
import math,csv,json
from collections import defaultdict
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal as D,getcontext
from functools import lru_cache
from itertools import combinations_with_replacement,product
getcontext().prec=115
rt=D(3).sqrt()
OUT=Path('results/tuned')
K=5
def times(w,v):
    a,b=w;c,d=v
    return a*c+3*b*d,a*d+b*c
def inc(tab,key,w):
    a,b=tab.get(key,(0,0))
    tab[key]=(a+w[0],b+w[1])
def merge(A,B):
    out={}
    for x,w in A.items():
        for y,v in B.items():
            if len(x)+len(y)<=K:inc(out,tuple(sorted(x+y)),times(w,v))
    return out
def offsets(n,h):
    poly={(): (1,0)}
    for off in range(3):
        s={}
        for j in range(6):
            wt=(4+h if j<3 else 2-h, 4 if j==off else -2 if j<3 else 0)
            c=tuple(3*((j+(1 if j<3 else -1)*i)%3)+i for i in range(3))
            for bits in range(1,8):
                inc(s,tuple(sorted(c[i] for i in range(3) if bits>>i&1)),wt)
        a={}; p={(): (1,0)}
        for r in range(K+1):
            u=math.comb(n//3,r)*18**(K-r)
            for o,(x,y) in p.items():inc(a,o,(u*x,u*y))
            if r<K:p=merge(p,s)
        poly=merge(poly,a)
    return poly
def fall(a,i):
    return math.prod(range(a-i+1,a+1))
def collapse(sample):
    c=[0]*9
    for i in sample:c[i]+=1
    return tuple(c)
@lru_cache(None)
def mapping(k):
    # For a fixed ordered list of old-slot/color categories, all new assignments.
    # The same route pattern may have several different paired-word endpoints.
    targets=list(combinations_with_replacement(range(9),k))
    routes={}
    for old in targets:
        rows=tuple(v//3 for v in old)
        colors=tuple(v%3 for v in old)
        local=defaultdict(lambda:defaultdict(int))
        for dest in product(range(3),repeat=k):
            t=collapse([3*i+j for i,j in zip(rows,dest)])
            obs=tuple(sorted(3*i+c for i,c in zip(dest,colors)))
            local[t][obs]+=1
        routes[old]=[(t,tuple(a.items())) for t,a in local.items()]
    return routes
def route(n,m,k,r,polys):
    # Each row is an old cell. Column order is the new readout cell.
    t=n//3
    entries=[t+4*m,t-2*m,t-2*m,t-2*m,t+m+r,t+m-r,t-2*m,t+m-r,t+m+r]
    assert min(entries)>=0 and max(entries)<=n and n>=K
    den=fall(n,k)**3
    law=[{} for p in polys]
    factor={}
    for old,path in mapping(k).items():
        raw=[p[old] for p in polys]
        for shape,end in path:
            if shape not in factor:
                norm=math.prod(fall(n,sum(shape[i:i+3])) for i in (0,3,6))
                assert den%norm==0
                factor[shape]=den//norm*math.prod(fall(v,c) for v,c in zip(entries,shape) if c)
            u=factor[shape]
            if not u:continue
            for idx,(a,b) in enumerate(raw):
                A,B=a*u,b*u
                for o,mult in end:inc(law[idx],o,(mult*A,mult*B))
    total=den*18**(3*K)*math.comb(3*n,k)
    for p in law:
        assert (total,0)==tuple(map(sum,zip(*p.values())))
        for x,y in p.values():
            assert (x>=0 and (y>=0 or x*x>=3*y*y)) or (y>=0 and x<0 and 3*y*y>=x*x)
    return law,total
def metrics(p,q,z):
    h=tv=chi=D(0)
    for w in p.keys()|q.keys():
        a,b=p.get(w,(0,0));u,v=q.get(w,(0,0))
        x=(D(a)+rt*b)/z
        y=(D(u)+rt*v)/z
        if x==0:
            assert y==0
            continue
        d=(D(u-a)+rt*(v-b))/z
        h+=(d/(x.sqrt()+y.sqrt()))**2/2
        tv+=abs(d)/2
        chi+=d*d/x
    return h,tv,chi
def check_thin(p,z,q,v,k):
    for P,Q0 in zip(p,q):
        marg={}
        for word,(x,y) in P.items():
            for j in range(k):inc(marg,word[:j]+word[j+1:],(x,y))
        for a in marg.keys()|Q0.keys():
            assert all(s*v==t*z*k for s,t in zip(marg.get(a,(0,0)),Q0.get(a,(0,0))))
def check_pairs(n,m,r,laws,total):
    # Derivation via two-site covariance, independent of the selected-subset enumeration.
    def eps(a,b):return [0,1,-1][(b-a)%3]
    def g(a,b):return Q(int(a==b))-Q(1,3)
    s=Q(6*m,n);e=Q(2*r,n)
    a0=[2,-1,-1];b0=[0,1,-1]
    for w in combinations_with_replacement(range(9),2):
        (a,i),(b,j)=map(lambda i:divmod(i,3),w)
        x=g(a,b)
        V=x+(x-s*s*a0[a]*a0[b]/6-e*e*b0[a]*b0[b]/2)/(3*(n-1))
        for h,law in zip(HS,laws):
            mass=Q(n*n,9)+Q(n,3)*V*g(i,j)+Q(n*h,18)*s*e*eps(a,b)*eps(i,j)
            mass-=Q(n,3)*(a==b and i==j)
            prob=mass*(1+int(w[0]!=w[1]))/(3*n*(3*n-1))
            assert law.get(w,(0,0))==(prob*total,0)
def row(n,m,k,i,law,total,tag):
    h,tv,chi=metrics(law[0],law[i],total)
    rho=D(HS[i])/2
    leading=D(16)*k*(k-1)*rho**2/27/n**5
    slope=D(n-54*m*m-3*m)/m
    raw4=3*rho**4*(D(6)/81**2)*slope**2/n**5
    return dict(n=n,m=m,series=tag,k=k,rho=float(rho),H2=float(h),TV=float(tv),
                chi2=float(chi),I_B=float(leading),error=float(8*h/leading-1),
                A4=float(raw4),BoverA4=float(8*h/raw4) if raw4 else None)
def write(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def cases():
    for m in (1,4,16,64,256):
        for tag,n in [('tuned',54*m*m+3*m),('early',54*m*m-51*m+15),('late',54*m*m+57*m+12)]:
            assert round((math.sqrt(216*n+9)-3)/108)==m
            yield tag,n,m
    for n,m in [(84,1),(111,1),(129,2)]:yield 'audit',n,m
    for n in (6,12,24,36,45,51,54,60):
        yield 'extra',n,1
HS=[0,1,2]
def collect(tag,n,m):
    pol=[offsets(n,h) for h in HS]
    plus={};score=[]
    for k in (2,3,4,5):
        law,z=route(n,m,k,1,pol)
        if k==2:
            check_pairs(n,m,1,law,z)
        if k<=3:
            minus,w=route(n,m,k,-1,pol)
            assert w==z
            if k==2:check_pairs(n,m,-1,minus,z)
            for obs in law[0]:
                for j in (1,2):
                    assert all(a+b==c+d for a,b,c,d in zip(law[j][obs],minus[j][obs],law[0][obs],minus[0][obs]))
        if k>=3:check_thin(law,z,*plus[k-1],k)
        plus[k]=law,z
        for j in (1,2):
            rr=row(n,m,k,j,law,z,tag)
            l,u,prec=certificate(law[0],law[j],z)
            assert l>0 and abs(float(Q(l,prec))/rr["H2"]/8-1)<1.e-13
            rr.update(cert_low=str(l),cert_high=str(u),scale=str(prec))
            score.append(rr)
    # Rank one has no pair or three-mark response. Compare to T29 at n=57 also.
    for k in (2,3,4,5):
        if k>=4 and n!=57:break
        law,z=route(n,m,k,0,pol)
        if k<=3:
            assert law[0]==law[1]==law[2]
        else:
            known=[x for x in csv.DictReader((OUT/'marks.csv').open()) if x['n']=='57']
            for j,key in [(1,'1/2'),(2,'1')]:
                h,tv,chi=metrics(law[0],law[j],z)
                v=next(x for x in known if x['rho']==key)
                for x,field in [(h,'H'),(tv,'TV'),(chi,'chi')]:
                    assert abs(float(x)/float(v[field+str(k)])-1)<1.e-13
    return score
def run():
    OUT.mkdir(exist_ok=True,parents=True)
    obs=[]
    for tag,n,m in cases():
        obs.extend(collect(tag,n,m));print('OK',n,flush=True)
    write('boundary.csv',obs)
    test=[t for t in obs if t['m']==256]
    keys=[abs(t['error']) for t in test]
    assert len(keys)==24
    from tuned_orthogonal import pi
    calib=[]
    for t in test:
        if t['k']!=2 or t['series']=='tuned':continue
        n,m,r=t['n'],t['m'],Q(t['rho'])
        norm,_=pi(n);s=Q(6*m,n)
        kappa=(Q(2,9)-Q(2*n-1,6)*s**2-Q(3*n-2,18)*s**3)/(n-1)**2
        v=n**5*(6*kappa*r*(r+(1-r)/n))**2/norm
        calib.append(dict(n=n,rho=float(r),fourth=float(v),limit=float(8*r**4),error=float(v/(8*r**4)-1)))
    rep=dict(tested=len(test),passed=sum(x<.01 for x in keys),max_error=max(keys),exact_fourth=calib,
             precision=getcontext().prec,rows=len(obs))
    (OUT/'boundary.json').write_text(json.dumps(rep,indent=2)+'\n')
    print(rep)
def by_precision(x,y,den,scale):
    # Outward rounding in the quadratic field. No floating-point decisions.
    b=math.isqrt(3*scale*scale)
    a=x*scale+y*b
    l=(a+min(y,0))//den
    r=-((-a-max(y,0))//den)
    return max(l,0),max(r,0)
def certificate(p,q,den,scale=10**142):
    l=0;u=0
    for w in p.keys()|q.keys():
        s,t=by_precision(*p.get(w,(0,0)),den,scale)
        x,y=by_precision(*q.get(w,(0,0)),den,scale)
        l+=math.isqrt(x*s)
        u+=math.isqrt(y*t)+1
    return max(8*(scale-u),0),max(8*(scale-l),0),scale
def compare():
    # Cross-geometry comparison. A at the earlier sizes is a floating calculation.
    keys=[r for r in csv.DictReader((OUT/'near.csv').open()) if int(r['shift'])]
    B=[r for r in csv.DictReader((OUT/'boundary.csv').open()) if r['rho']=='1.0' and int(r['m'])==1]
    def e(x,L):
        t=math.log1p(-x)*L
        return (1-math.sqrt(-math.expm1(2*t)))/2,math.exp(t)/2
    rows=[]
    for a in keys:
        n=int(a['n']);p=float(a['H2']);diag=float(a['diagnostic'])
        b=[r for r in B if n==int(r['n'])]
        assert len(b)==4
        for r in b:
            k=int(r['k']);h=float(r['H2'])
            eA=e(p,10**10);eB=e(h,10**10)
            eBudget=e((math.sqrt(p)+2*math.sqrt(1.e-11/2))**2,10**10)
            rows.append(dict(n=n,k=k,A=p,B=h,ratio=h/p,A_diagnostic=diag,
                  A_if_budget=eBudget[0],A_low=eA[0],A_high=eA[1],B_low=eB[0],B_high=eB[1]))
    assert len(rows)==40
    write('boundary_compare.csv',rows)
    print([x for x in rows if x['n']==57 and x['k']==2])

if __name__=='__main__':
    import sys
    if '--compare' in sys.argv: compare()
    else: run()

