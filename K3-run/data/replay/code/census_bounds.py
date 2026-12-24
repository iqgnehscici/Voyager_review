"""One-sided finite-size certificates via degree-eight Newton integration.
No large matrix of all table probabilities, and no claim of a matching upper bound.
"""
from itertools import product,permutations
from math import comb,prod,factorial as fac
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import json
from boundary import fall, by_precision, OUT
from tuned_rivals import p0
def row(z,n):
    a,b,c,d=z
    return (a,b,n-a-b),(c,d,n-c-d),(n-a-c,n-b-d,a+b+c+d-n)
D=8
terms=sorted((u for u in product(range(D+1),repeat=4) if sum(u)<=D),key=sum)
index={a:i for i,a in enumerate(terms)}
L=len(terms);assert L==495
def multi(x,u):return prod(fall(z,h)//fac(h) for z,h in zip(x,u))
def subtract(u,v):return tuple(a-b for a,b in zip(u,v))
mul=[[(j,index[subtract(t,v)]) for j,v in enumerate(terms) if min(subtract(t,v))>=0] for t in terms]
def conv(x,y):
    return [sum(x[i]*y[j] for i,j in row0) for row0 in mul]
# weights for evaluating a functional from its moments in binomial coordinates
invdiff=[[(i,(-1)**sum(subtract(t,terms[i]))*multi(t,terms[i])) for i,_ in line]
         for t,line in zip(terms,mul)]
def interpolate(values):
    return [sum(w*values[j] for j,w in l) for l in invdiff]
def dot(x,y):return sum(u*v for u,v in zip(x,y))
def pulse(n,h):
    # Choices of source-cell pattern on a single triple. These are
    # the ordinary binomial generating polynomials in four free counts.
    z=[1]+[0]*(L-1);null=[0]*L
    def times(u,v):
        a,b=u;c,d=v
        return ([x+3*y for x,y in zip(conv(a,c),conv(b,d))],
                [x+y for x,y in zip(conv(a,d),conv(b,c))])
    cur=z,null
    for s in range(3):
        tt=null.copy();vv=null.copy()
        for perm in permutations(range(3)):
            cyc=(perm[1]-perm[0])%3==1
            q=tuple(int(perm[j]==i) for i in range(2) for j in range(2))
            a,b=((4+h,4 if perm[0]==s else -2) if cyc else (2-h,0))
            for i,u in enumerate(terms):
                if sum(u)>2:break
                tt[i]+=a*multi(q,u);vv[i]+=b*multi(q,u)
        assert tt[0]==18 and vv[0]==0
        tt[0]=0;X=z,null;acc=[null.copy(),null.copy()]
        for j in range(D+1):
            w=18**(D-j)*comb(n//3,j)
            for l in range(2):acc[l]=[a+w*b for a,b in zip(acc[l],X[l])]
            if j<D:X=times(X,(tt,vv))
        cur=times(cur,acc)
    delta=[multi((-n//3,)*4,t) for t in terms]
    return [conv(v,delta) for v in cur],18**(3*D)
def crossing(n,m):
    # Back-propagate D0 and its square at 495 interpolation nodes,
    # conditional on each old table. Common integral denominators.
    den=fall(n,D)*fac(D)
    def cond(u,v):
        basis=[fall(u,a+b)*fall(v,c+d)*(den//(fall(n,a+b+c+d)*fac(a)*fac(b)*fac(c)*fac(d)))
               for a,b,c,d in terms]
        @lru_cache(None)
        def response(x,y):
            xx=[fall(x,j) for j in range(D+1)];yy=[fall(y,j) for j in range(D+1)]
            return [w*xx[a+c]*yy[b+d] for w,(a,b,c,d) in zip(basis,terms)]
        return response
    p=n//3
    first=cond(p+4*m,p-2*m);second=cond(p-2*m,p+m)
    values=[p0(u,n) for u in terms]
    factor=2*n*n*(3*n-2)
    targets=[interpolate(values),interpolate([x*x for x in values])]
    outputs=[[],[]]
    for t in terms:
        x,y,z=row(tuple(a+p for a in t),n);assert min(x+y+z)>=0
        pol=conv(conv(first(*x[:2]),second(*y[:2])),second(*z[:2]))
        assert pol[0]==den**3
        for i in range(2):outputs[i].append(dot(pol,targets[i]))
    return [(interpolate(val),den**3*factor**(i+1)) for i,val in enumerate(outputs)]
def evaluate(n,m):
    bx=crossing(n,m)
    full={}
    for h in [0,2]:
        v,den=pulse(n,h)
        full[h]=[[Q(dot(coeff,y),den*d) for y in v] for coeff,d in bx]
    w=sum((full[j][1][0] for j in full),Q(0))
    y=sum((full[j][1][1] for j in full),Q(0))
    dx=full[2][0][0]-full[0][0][0]
    assert full[2][0][1]==full[0][0][1]
    s=Q(6*m,n)
    k=(Q(2,9)-Q(2*n-1,6)*s*s-Q(3*n-2,18)*s**3)/(n-1)**2
    assert dx==6*k
    # subtract common midpoint from D0 to sharpen the upper denominator
    a,b=map(lambda j:(full[0][0][j]+full[2][0][j])/2,[0,1])
    w-=2*(a*a+3*b*b);y-=4*a*b
    scale=10**142
    u,v=by_precision(w.numerator*y.denominator,y.numerator*w.denominator,
                     w.denominator*y.denominator,scale)
    assert u>0 and v>=u
    lo=2*dx**2*scale/v
    return dict(n=n,m=m,dD=str(dx),sum_ms=[str(w),str(y)],bound=str(lo),lower8H2=float(lo))
def main():
    import csv
    inputs=list(csv.DictReader((OUT/'boundary.csv').open()))
    rows=[]
    for n,m in [(57,1),(84,1),(111,1),(123,1),(129,2)]:
        data=evaluate(n,m)
        a=Q(data['bound'])
        comparisons=[]
        for x in inputs:
            if int(x['n'])!=n or float(x['rho'])!=1.:continue
            b=Q(int(x['cert_high']),int(x['scale']))
            comparisons.append(dict(k=int(x['k']),lower_div_upper=float(a/b),A_H2_bigger=bool(a>b)))
        assert len(comparisons)==4
        data['orders']=comparisons;rows.append(data);print(n,data['lower8H2'],comparisons,flush=True)
    (OUT/'census_certificate.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()

