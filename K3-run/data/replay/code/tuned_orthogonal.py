"""T26c same-data check after the missing mixed term was identified."""
import json,csv
from functools import lru_cache
from itertools import product
from math import comb,sqrt,prod
from fractions import Fraction as F
import tuned_moments as t
from tuned_rivals import p0, hypotheses
BASE=t.BASE

@lru_cache(None)
def pi(n):
    # Exact Newton weights of the true uniform table in the four free variables.
    d=9; den=t.fall(3*n,d)*t.fac(d)
    ch={}
    for z in product(range(1+d),repeat=4):
        if sum(z)>d: continue
        a,b,c,h=z
        num=t.fall(n,a+b)*t.fall(n,c+h)*t.fall(n,a+c)*t.fall(n,b+h)
        div=t.fall(3*n,sum(z))*prod(t.fac(x) for x in z)
        assert den%div==0
        k0=num*(den//div)
        for p in product(*(range(1+x) for x in z)):
            ch[p]=ch.get(p,0)+k0*((-1)**(sum(z)-sum(p)))*prod(comb(i,j) for i,j in zip(z,p))
    assert sum(ch.values())==den
    e0=e1=e2=q=0
    for z,v in ch.items():
        u=p0(z,n)
        _,i,j=t.testpol(z,n)
        e0+=v*u;e1+=v*u*i;e2+=v*u*j;q+=v*u*u
    assert e0==0 and q>0 and e1==-e2
    scale=2*n**2*(3*n-2)
    # e1/q ratio for J1 carries a factor sqrt(3/n)
    return F(q,den*scale**2),F(e1*scale,q*32*n**2)

def row(y):
    n,m,a,b=map(int,[y['n'],y['m'],y['a'],y['b']]);r=float(y['rho'])
    var,h=pi(n);target=hypotheses(r)['H3'][0]
    # J1 and J2 after multiplication by n^3, the D projection removed over Q(sqrt(3)).
    coef=F(y['quartic'])*h
    def calc(w,e):
        return n**3*(float(w)+float(e)*sqrt(3))*sqrt(3/n)
    r1=calc(F(y['fifth_rational'])-coef,F(y['fifth_sqrt3']))
    r2=calc(F(y['second_rational'])+coef,F(y['second_sqrt3']))
    return dict(n=n,m=m,a=a,b=b,rho=r,var_exact=str(var),cov_over_var_scaled=str(h),raw1=float(y['J1']),
                raw2=float(y['J2']),offset=calc(coef,0),res1=r1,res2=r2,target=target,
                err1=abs(r1/target-1),err2=abs(r2),within=abs(r1/target-1)<.02 and abs(r2)<.005)
def main():
    data=[row(y) for y in csv.DictReader((BASE/'moments.csv').open()) if int(y['move'])]
    for m in (320,512):
        for a,b in ((3,0),(0,0),(3,3),(3,-3)):
            n=54*m*m+a*m+b
            raw={h:t.tile(n,h)[0] for h in (0,1,2)}
            for y in t.moments(n,m,[(h,raw[h]) for h in (2,1)],raw[0]):
                data.append(row(dict(y,m=m,a=a,b=b)))
    with (BASE/'residuals.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader();w.writerows(data)
    info={}
    for m in (256,320,512):
        d=[y for y in data if y['m']==m]
        info[m]=dict(hits=sum(y['within'] for y in d),total=len(d),err1=max(y['err1'] for y in d),
                     err2=max(y['err2'] for y in d))
    print(info)
    (BASE/'residuals.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':main()
