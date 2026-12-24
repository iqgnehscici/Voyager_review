"""G10 locked analysis. Needs only the compact integer matrices and the registered names."""
from pathlib import Path
from fractions import Fraction as F
import csv,json,math,hashlib
import numpy as np
from duo_fields import N,key,evaluate,together,write
from duo_info import assess
root=Path('results/duo')
def run():
    if not __debug__:raise RuntimeError("Use python without -O")
    name=Path('checks/G10_names.json')
    assert hashlib.sha256(name.read_bytes()).hexdigest()=='6f919b52d4e796970a4cfbd6dc71b114f8fa5b2401d3529b7d0e14663a9f1112'
    files=json.loads(name.read_text())
    with np.load(root/'tables.npz',allow_pickle=False) as h:
        g={k:h[k] for k in h.files}
    assert g['S'].shape==(64,20,30,30) and g['S'].dtype==np.int64
    cases=[(v,int(m),u) for v,m,u in g['layout']]
    assert cases==[('last',i,d) for i in (1,2,4,8,16,32,64) for d in (('none',) if i==1 else ('none','far','near'))]+[('speed',4,'none')]
    rows=[]
    for i,meta in enumerate(files):
        t,k=meta['T'],meta['id']
        assert (t,k)==(g['T'][i],g['id'][i])
        order=g['order'][i]
        assert np.array_equal(order,key(t,k))
        assert g['nt'][i]=={'044':169,'056':136}[t] and 0<=g['j'][i]<g['nt'][i]
        for j,(v,m,d) in enumerate(cases):
            rec=[g[f][i,j] for f in ('S','a','b','cells','contacts')]
            result=evaluate(rec,order)
            rows.append(dict(T=t,id=k,view=v,m=m,shift=d,idx=int(g['j'][i]) if v=='last' else -1,
                      time=float(g['time'][i]) if v=='last' else 0.,**result))
    write(root/'start.csv',rows)
    means=together(rows)
    assert len(means)==40 and all(r['starts']==32 for r in means)
    write(root/'summary.csv',means)
    def get(t,m=4,d='none',v='last'):
        return next(x for x in means if (t,m,d,v)==(x['T'],x['m'],x['shift'],x['view']))
    cold,warm='044','056'
    tests={}
    for t,size,cut in [(cold,169,2),(warm,136,1)]:
        y=[r for r in rows if r['T']==t and r['m']==4 and r['shift']=='none' and r['view']=='last']
        assert len(y)==32
        p=sum(F(r['p_exact']) for r in y)/32
        a=assess(p,size)
        assert abs(a['p']-get(t)['p'])<1.e-15
        a.update(correct_queries=str(p*32*N),query_count=32*N,starts=32,grid_times=size,
                 target_strict=cut,clears=a['bits']>cut,tied_rows=sum(r['ties'] for r in y),
                 full_range=[min(r['p'] for r in y),max(r['p'] for r in y)],
                 perfect_starts=sum(r['p_exact']=='1' for r in y),
                 minmax_delay=[min(r['time'] for r in y),max(r['time'] for r in y)])
        tests[t]=a
    c=get(cold);w=get(warm)
    contrasts=dict(A=dict(cold_acc=c['p']>=.90,cold_z=c['z']>=12,cold_share=c['fraction']>=.22),
                   B=dict(warm_acc=w['p']>=.75,cold_advantage=c['p']-w['p']>=.03,
                          larger_share=c['fraction']-w['fraction']>=.04),
                   C={},D={},E={})
    for t in [cold,warm]:
        contrasts['C'][t]=get(t)['p']-get(t,2)['p']>=.25
        contrasts['D'][t+'_far']=get(t,4,'far')['p']<=.08
        contrasts['D'][t+'_speed']=get(t,4,'none','speed')['p']<=.08
        for m in [1,64]:
            rr=[r for r in rows if r['T']==t and r['m']==m and r['shift']=='none']
            assert len(rr)==32
            contrasts['E'][t+'_'+str(m)]=all(r['p_exact']=='1/30' and r['ties']==N for r in rr)
    out=dict(population=tests,table=contrasts,checks={k:all(d.values()) for k,d in contrasts.items()},
             cold_minus_warm=dict(success=c['p']-w['p'],share=c['fraction']-w['fraction']),
             identifies_population_information='Only averaged over fixed starts for whole grids under the stated iid and completeness assumptions',
             union_error_conditional=.05)
    text=json.dumps(out,indent=2)+'\n'
    (root/'decisions.json').write_text(text)
    print(text)
if __name__=='__main__':run()

