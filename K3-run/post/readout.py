"""Read only the saved summaries. No simulation or changes to locked decisions."""
import csv,json,math,functools,sys
from pathlib import Path
import numpy as np
R=Path('results')
den=('HS58','HS55')
views=('raw','cage','group')
def folder(tag):
    return R/tag/('size' if tag=='HS4700' else 'test')
@functools.lru_cache(None)
def tab(p):
    with Path(p).open(encoding='utf8',newline='')as f:return list(csv.DictReader(f))
@functools.lru_cache(None)
def doc(p):return json.loads(Path(p).read_text(encoding='utf8'))
def subset(rows,**kwargs):
    return [q for q in rows if all(q[k]==str(x)for k,x in kwargs.items())]
def pick(rows,**kw):
    result=subset(rows,**kw)
    assert len(result)==1,(kw,len(result))
    return result[0]
def summary(t,arm='MD',view='raw',file='summary.csv',**kw):
    return pick(tab(folder(t)/file),arm=arm,view=view,**kw)
def point(t,arm='MD',view='raw',key='Xi'):return float(summary(t,arm,view)[key])
def limit(t,v):return pick(doc(folder(t)/'limits.json')['limits'],view=v)
def ci(t,view,key,arm='L'):
    return pick(tab(folder(t)/'intervals.csv'),arm=arm,view=view,target=key)
def values(r,*names):return tuple(float(r[q])for q in names)
def bounds(t,v,k,a='L'):return values(ci(t,v,k,a),'ratio','lower','upper')
def quant(t,arm,ty,base=None):
    return pick(tab((folder(t) if base is None else R/t/base)/'marginals.csv'),arm=arm,species=ty)
def prop(t,arm,sp,base=None):return float(quant(t,arm,sp,base)['relative_corr'])
def turn(t,a,k):return pick(tab(folder(t)/'turnover-estimates.csv'),arm=a,target=k)
def share(t,v,eps=0.):
    return pick(tab(folder(t)/'shared-input-consequence.csv'),model=('raw_one_site_per_cell'if v=='raw'else'private_group'),tolerance=eps)
def size(v):
    return pick(tab(folder('HS4700')/'comparison.csv'),view=v)
def ranges(t,cell,v='group'):
    vals=[float(r['Xi'])for r in subset(tab(folder(t)/'geometry/sensitivity.csv'),arm='MD',view=v,shift=cell)]
    return min(vals),max(vals)
def getarchive(src,coh,v):
    return pick(tab(R/'archive/pilots.csv'),source=src,cohort=coh,view=v)
def printdata(t):
    f=folder(t)
    print(t)
    print(doc(f/'decision.json'))
    print('limits',[(v,*[round(a,6)for a in values(limit(t,v),'Xi','F','lower','criterion','a1','log_e')])for v in ('raw','group')])
    for arm in ('MD','private','P','S','L','vector','E2','E4'):
        a=summary(t,arm)
        print(arm,'WD, Xi 3',*np.round([float(a['W']),float(a['D']),*[point(t,arm,v)for v in views]],5),end='  ')
        if arm not in ('MD','private'):
            print('corr A B, power, q10',*np.round([*[prop(t,arm,j)for j in [0,1]],doc(f/'screens.json')[arm]['spectrum_ratio'],*[float(quant(t,arm,j)['r10'])for j in [0,1]]],4))
        else:print()
    for v in ('raw','cage','transfer'):
        print(v,'L',*[np.round(bounds(t,v,k),5)for k in ('W','D')])
    for a in ('E2','E4','private'):
        print(a,'cage contrast',np.round(bounds(t,'cage','MD_over_model_Xi',a),5))
    for view in ('raw','cage'):
        print(view,'F, retrieval, loss/W',np.round(values(summary(t,'MD',view),'F','retrieval','frac'),5))
    for a in ('MD','L'):
        print(a,'turnover, corr, bad',*[round(float(turn(t,a,k)['mean']),5)for k in ('turnover','association','any_overlap')])
if __name__=='__main__':
    for tag in sys.argv[1:] or den:printdata(tag)
