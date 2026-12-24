"""T36. Detect finite fourth-to-fifth coupling under an exact half split."""
import tuned_moments as t, tuned_orthogonal as g, boundary as b
from fractions import Fraction as F
from math import sqrt
import json

def coeff(n):
    grid=[-1,1,2,3]
    arms=[(h,t.tile(n,h)[0]) for h in grid]
    rows=t.moments(n,n//6,arms,t.tile(n,0)[0])
    h=g.pi(n)[1]
    out=[]
    for x,y,sign in [('fifth_rational','fifth_sqrt3',1),('second_rational','second_sqrt3',-1)]:
        for residual in [False,True]:
            a={s:F(r[x])-sign*F(r['quartic'])*h*residual for s,r in zip(grid,rows)}
            b1={s:F(r[y]) for s,r in zip(grid,rows)}
            def fit(p):
                l=4*p[1]-p[2];q=p[2]-l
                for s in p:assert p[s]==F(s,2)*l+F(s,2)**2*q
                return l,q
            for power,(u,w) in enumerate(zip(fit(a),fit(b1)),start=1):
                v=n*(float(u)*sqrt(3)+3*float(w))
                expected=(5*(sqrt(3)-1) if sign==1 else 0) if power==1 else (
                    0 if residual else -sign*5*sqrt(3))
                out.append(dict(n=n,J=1 if sign==1 else 2,remove4=int(residual),
                     power=power,rat=str(3*n*w),surd=str(n*u),coefficient=v,
                     target=expected,err=abs(v-expected)))
    return out
if __name__=='__main__':
    b.OUT.mkdir(parents=True,exist_ok=True)
    vals=[r for j in range(13) for r in coeff(6*2**j)]
    err=max(v['err'] for v in vals if v['n']==24576)
    result=dict(rows=len(vals),endpoint=24576,max_error=err,passed=bool(err<.005))
    b.write('split_coeff.csv',vals)
    (b.OUT/'split_coeff.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)

