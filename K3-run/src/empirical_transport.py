"""Run the same panel-level transport on external records, without refitting thresholds."""
from transport import fit
from phase import source,now
from pilot import write_json,csvout,aggregate
from measure import scorevec,grouped,summarize
import sys,time,json
from pathlib import Path
import numpy as np

def run(tag):
    if tag=='HSpub':group,state,ids='HSpub','10000',[1001]
    elif tag in ('GB23','GB30'):
        n=300 if tag=='GB23' else 3000
        group,state,ids='GB',('23-40-test' if n==300 else '30-05-test'),range(n//2+1,n+1)
    else:
        assert tag in ('HS55','HS58') and Path('results',tag,'test','decision.json').exists()
        group,state,ids=tag,'test',range(json.loads(Path('locks/confirmatory.json').read_text())[tag]['n'])
    d=Path('results',group,state,'transport');d.mkdir(parents=True,exist_ok=True)
    rows=[];freq=[];t=time.perf_counter()
    for j,i in enumerate(ids):
        p=d/f'{i}.json'
        if not p.exists():
            x,z,L,u,G,c=source(group,state,i)
            v,trace,spectral=fit(x,L,u,(group,state,i,'transport4'))
            delta=float(np.max(np.abs(u.mean(0)-v.mean(0))))
            assert delta<1.e-10
            for k in range(u.shape[-1]):
                np.testing.assert_array_equal(np.sort(u[:,:,k],axis=0),np.sort(v[:,:,k],axis=0))
            a={n:summarize(scorevec(v,z,c,g))[0]for n,g in [('raw',None),('cage',G)]}
            a['group']=summarize(grouped(x,v,L,c)[0])[0]
            write_json(p,dict(stats=a,loss=trace,spec=spectral,velocity_mean_error=delta))
        rec=json.loads(p.read_text())
        for v,res in rec['stats'].items():rows.append(dict(id=i,view=v,error=min(rec['loss']),**res))
        for f in rec['spec']:freq.append(dict(id=i,**f))
        if j%40==0:print(now(),tag,j+1,'target residual',min(rec['loss']),'s',round(time.perf_counter()-t,2),flush=True)
    csvout(d/'by-start.csv',rows);csvout(d/'spectra.csv',freq)
    sums=[]
    for v in ('raw','cage','group'):
        r=[q for q in rows if q['view']==v]
        sums.append(dict(view=v,**aggregate(r),spectral_err=np.mean([t['error']for t in r]),max_spectral_err=np.max([t['error']for t in r])))
    csvout(d/'summary.csv',sums)
    print(tag,'Xi',[(r['view'],round(r['Xi'],4))for r in sums],'mean spectral error',sums[0]['spectral_err'],flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:run(tag)
