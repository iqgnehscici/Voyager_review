"""Additional cutoffs specified in protocol 32 for the same five curves. No modification to protocol 31."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
import rank_analysis as r
def main():
    r.GATES=(120,940)
    cases=[(0,'binary','lower',F(2)),(0,'smooth','lower',F(2)),(1,'binary','upper',F(31,10)),
           (1,'binary','lower',F(2)),(0,'relative','lower',F(2))]
    out=[]
    for i,kind,side,u in cases:
        t=r.STATES[i]
        inp=r.gather(t,4,kind,r.read(t))[0]
        e=dict(T=t,kind=kind,side=side,**r.check(inp,side,u),brackets=r.invert(inp,side))
        if not out:e['nested4']=r.check(inp,side,F(4))
        out.append(e)
    gap={}
    for t in r.GATES:
        a=out[0]['brackets'][str(t)].get('certified')
        b=out[2]['brackets'][str(t)].get('certified')
        if a is not None and b is not None:
            diff=F(str(a))-F(str(b))
            gap[str(t)]=dict(capped_gap=float(diff),above_point_six=diff>F(3,5))
    p=dict(thresholds=list(r.GATES),rows=out,gap=gap)
    (r.OUT/'sensitivity.json').write_text(json.dumps(p,indent=1,allow_nan=False)+'\n')
    print('G6A at',r.GATES,[x['test'] for x in out],gap)
if __name__=='__main__':main()

