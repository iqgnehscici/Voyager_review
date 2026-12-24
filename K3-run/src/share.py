"""Consequences of a lower limit for a fixed independent-input representation."""
import json,sys
from pathlib import Path
from pilot import csvout
def run(d):
    d=Path(d);limits=json.loads((d/'limits.json').read_text())['limits']
    upper=json.loads((d/'upper.json').read_text())
    rows=[]
    for z in limits:
        v=z['view'];m=upper[v]['M']
        assert abs(z['Xi']-upper[v]['estimate'])<1.e-10
        for name,a in ([('raw_one_site_per_cell',z['a1'])]if v=='raw'else [('private_group',1.),('one_group_per_cell',z['a1'])]):
            assert m>a
            for tol in (0.,.1):
                t=z['lower']*(1-tol)/(1+tol)
                share=0. if t<=a else m/(m-a)*(1-a/t)
                assert 0<=share<=1.
                rows.append(dict(view=v,model=name,alpha=z['alpha'],a=a,M=m,lower=z['lower'],tolerance=tol,
                     compatible_ratio_lower=t,min_explained_fraction=share,min_max_relative_error=max(0.,(z['lower']-a)/(z['lower']+a))))
    csvout(d/'shared-input-consequence.csv',rows)
    print(d,'shares',[(r['model'],r['tolerance'],round(r['min_explained_fraction'],4))for r in rows])
if __name__=='__main__':
    for d in sys.argv[1:]:run(d)
