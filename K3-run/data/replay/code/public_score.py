"""T49 predeclared joint decisions. Exact integer products on the reduced pair tables."""
import math,json,csv,sys
from pathlib import Path
from fractions import Fraction as F
from scipy.special import logsumexp
import public_stats as ps
from step_exact import Curve,direct,equal,times,passed,dec

goals={'044':(F(2),F(2,3)),'056':(F(11,10),F(1,2))}
def argument(kind,q):
    if kind=='Xi':
        assert q>0
        return q
    assert kind=='F' and q<=1
    return 1/(1-q) if q<1 else None
def bound(kind,curve,penalty):
    def val(q):
        return times(curve.val(argument(kind,q)),penalty)
    def yes(j):
        return passed(val(F(j,res)),80)
    res=10**6
    i,j=(1 if kind=='Xi' else 0),res
    if not yes(i):
        return dict(bound=False,reason='floor')
    if kind=='Xi':
        while j<res*10**6 and yes(j):i,j=j,2*j
    if yes(j):
        return dict(bound=False,reason='range')
    while i+1<j:
        m=(i+j)//2
        if yes(m):i=m
        else:j=m
    assert yes(i) and not yes(j)
    return dict(bound=True,lo=i/res,hi=j/res,e_lo=dec(val(F(i,res))),e_hi=dec(val(F(j,res))))
def run(arm):
    assert arm in ['pilot','reserved']
    result=[];out=Path('results')/arm
    total=[]
    for t in ps.armT:
        data,pr,nt,sm,rows=ps.load(arm,t)
        n=len(pr)
        assert n==(8 if arm=='pilot' else 40) and nt=={'044':169,'056':136}[t]
        total+=rows
        summary=dict(summary=sm,tests=[])
        sel=math.prod(pr)
        for name,inp,q in zip(['Xi','F'],data,goals[t]):
            beta=argument(name,q)
            curve=Curve(inp,'lower')
            e=curve.val(beta)
            assert equal(e,direct(inp,'lower',beta))
            lg=logsumexp(ps.gain(inp,1/beta).sum(axis=0))-math.log(len(ps.g.BETS))
            assert abs(math.log(e[0])-math.log(e[1])-float(lg))<1.e-8
            rec=dict(kind=name,goal=str(q),cut=80)
            for label,penalty in [('G1',(sel.numerator,sel.denominator)),('uniform',(1,nt**n)),('unadjusted',(1,1))]:
                r=times(e,penalty)
                b=bound(name,curve,penalty)
                rec[label]=dict(e=dec(r),cross=passed(r,80),**b)
            if arm=='reserved':
                rec["decision"]="cleared" if rec['G1']['cross'] else "unresolved"
            print(arm,t,name,q,[(k,rec[k]['e'],rec[k].get('lo')) for k in ('G1','uniform','unadjusted')],flush=True)
            summary['tests'].append(rec)
        result.append(summary)
        print(sm,flush=True)
    (out/'inference.json').write_text(json.dumps(result,indent=2)+'\n')
    with (out/'starts.csv').open('w',newline='') as f:
        r=csv.DictWriter(f,fieldnames=list(total[0]),lineterminator='\n');r.writeheader();r.writerows(total)
if __name__=='__main__':run(sys.argv[1])

