"""T26 b. Three frozen rivals for the fifth Hermite coefficients."""
import csv, json
from math import sqrt, prod, comb, factorial as fac
from itertools import product
from fractions import Fraction as F
from tuned_moments import BASE, testpol, fall, rows

def p0(z,n): # numerator D0 over 2*n^2*(3n-2)
    y=[x-n//3 for row in rows(z,n) for x in row]
    a,b,c,d=z
    xx=3*(3*(a*d-b*c)+n*(b+c-a-d))
    return 2*(3*n-2)*xx**2-18*(3*n-2)*sum(t**3 for t in y)-9*n*(2*n-1)*sum(t*t for t in y)+12*n**3
def reference(n):
    # Multivariate Newton differences of the product, including infeasible nodes.
    deg=9
    w={}
    for t in product(range(1+deg),repeat=4):
        if sum(t)>deg:continue
        w[t]=p0(t,n)*testpol(t,n)[1]
        assert (testpol(t,n)[0] %16 ==0)
    tot=F()
    for t in w:
        a,b,c,d=t
        num=(fall(n,a+b)*fall(n,c+d)*fall(n,a+c)*fall(n,b+d))
        den=fall(3*n,sum(t))*prod(fac(x) for x in t)
        coef=sum((-1)**(sum(t)-sum(u))*prod(comb(i,j) for i,j in zip(t,u))*w[u]
                 for u in product(*(range(1+x) for x in t)))
        tot+=F(num*coef,den)
    # Epi[D0 J1] times sqrt(n/3)
    return tot/(2*n*n*(3*n-2)*32*n*n)
def direct(n):
    ret=F()
    for z in product(range(n+1),repeat=4):
        h=sum(rows(z,n),())
        if min(h)<0: continue
        w=F(fac(n)**6,fac(3*n)*prod(fac(x) for x in h))
        ret+=w*testpol(z,n)[1]*p0(z,n)
    return ret/(2*n*n*(3*n-2)*32*n*n)
def hypotheses(r):
    A=(1-1/sqrt(3))*sqrt(2)/18
    return {'H1':(40*sqrt(2)*r*r/9,0,60*sqrt(3)),'H2':(60*A*r,60*A*r,10/sqrt(3)),
            'H3':(40*A*r,0,20*sqrt(3))}
def share(x,y,z):
    return x*x/12/(x*x/12+y*y/40+z*z/120)
def rel(x,t):return abs(x/t-1) if t else abs(x)
def main():
    refs={}
    for n in [6,12,54,57,222,54*256**2+3*256]:
        g=reference(n)
        if n<=12: assert direct(n)==g
        refs[n]={'over_sqrt3':str(g),'projection':float(g)*sqrt(3)}
    raw=list(csv.DictReader((BASE/'moments.csv').open()))
    final=[r for r in raw if int(r['move'])==256]
    table=[]
    for v in final:
        n,a,b,r,x,y,z=[float(v[k]) for k in ['n','a','b','rho','scaled','J1','J2']]
        for name,(j1,j2,ref) in hypotheses(r).items():
            obs=refs[max(refs)]['projection']
            ok=rel(y,j1)<.02 and rel(z,j2)<(.02 if j2 else .005) and rel(obs,ref)<.02
            matched=a==3 and b==0
            s=share(x*r*r,y,z);t=share(8*r*r/9,j1,j2)
            table.append(dict(model=name,n=int(n),a=int(a),b=int(b),rho=r,measured_J1=y,target_J1=j1,
                        measured_J2=z,target_J2=j2,reference=obs,pred_ref=ref,coeff_pass=ok,
                        measured_share4=s if matched else '',pred_share4=t if matched else '',
                        share_pass=(abs(s-t)<.005) if matched else ''))
    with (BASE/'rivals.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(table[0]),lineterminator='\n');w.writeheader();w.writerows(table)
    rates={}
    for name in hypotheses(1.):
        sub=[z for z in table if z['model']==name]
        rates[name]=dict(coefficient_matches=sum(z['coeff_pass'] for z in sub),
                  share_matches=sum(z['share_pass'] for z in sub if z['share_pass']!=''))
    f=[z for z in table if z['a']==3 and not z['b'] and z['model']=='H3']
    rep=dict(reference=refs,rates=rates,share4=[z['measured_share4'] for z in f],
             ratio=f[0]['measured_J1']/f[1]['measured_J1'],signatures=[(z['measured_J1'],z['measured_J2']) for z in f])
    print(rep)
    (BASE/'rivals.json').write_text(json.dumps(rep,indent=2)+'\n')
if __name__=='__main__':main()

