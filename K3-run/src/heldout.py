"""Validate the frozen roster and geometries, then sign off results without changing thresholds."""
from pathlib import Path
import sys
import numpy as np
from freeze import LOCK,verify,obj,digest,asjson,now
from decisions import indexed,table,decision
from cross_audit import read

def record(tag):
    assert tag in ('HS58','HS55')
    verify()
    f=obj(LOCK)
    folder=Path('results',tag,'test')
    rec,files=indexed(folder);m=table(rec)
    assert [v['id']for v in rec]==f[tag]['ids']
    assert all(q['role']=='test' and q['sha']==f[tag]['model_sha'] and q['lag']==f[tag]['lag'] and q['draws']==256 for q in rec)
    geo=read(folder.parent/'quality/test-starts.csv')
    l=f['launches']
    for j,file in enumerate(files):
        with np.load(file)as buf:
            assert buf['MD_length'].shape==(l,2000)
            for label in ('MD','P','S','L','E2','E4','vector'):
                npair=l*(l-1)//2 if label=='MD'else 128
                for view in ('raw','cage','group'):
                    tt=label+'_'+view
                    for key in ['W','D','Q']:
                        x=buf[tt+'_'+key]
                        assert x.shape==(npair,) and np.isfinite(x).all()
                        assert abs(x.mean()-m[label,view][j][key])<1.e-8
                    for key in ['a1','B_D']:
                        t=key+('_group'if view=='group'else '')
                        assert m[label,view][j][key]==float(geo[j][t])
                    if view!='group':assert buf[tt+'_hits'].shape==(l,l)
    summary,intervals=decision(folder,alpha=f['one_sided_alpha'],perm=True,formal=f[tag]['formal'])
    lim=obj(folder/'limits.json')
    for q in lim['limits']:
        assert q['a1']==f[tag]['geometry']['a1'+('_group' if q['view']=='group' else '')]
        assert q['starts']==len(rec) and q['launches']==l
    assert abs(lim['overlap']-obj(folder.parent/'quality/test-nve.json')['main_overlap']['mean'])<1.e-12
    receipt=dict(utc=now(),tag=tag,lock_sha=digest(LOCK),
        files={p.name:digest(p)for p in [*files,*[v.with_suffix('.json')for v in files],
        *[folder/q for q in ['decision.json','limits.json','intervals.csv','screens.json','summary.csv','by-start.csv','marginals.csv','spectra.csv']]]})
    dest=folder/'receipt.json'
    if dest.exists():assert obj(dest)['files']==receipt['files']
    else:asjson(dest,receipt)
    print(tag,'all frozen inputs, recorded outputs and endpoints checked',flush=True)

def compare():
    verify();f=obj(LOCK)
    summary={}
    for tag in ('HS58','HS55'):
        folder=Path('results',tag,'test')
        saved=obj(folder/'receipt.json')
        assert saved['lock_sha']==digest(LOCK)
        for name,sha in saved['files'].items():assert digest(folder/name)==sha
        lim=obj(folder/'limits.json')
        decision=obj(folder/'decision.json')
        assert decision['formal']==f[tag]['formal']
        summary[tag]=dict(n=f[tag]['n'],lag=f[tag]['lag'],overlap=lim['overlap'],eligibility=f[tag]['gates'],**decision)
    diff=summary['HS58']['overlap']-summary['HS55']['overlap']
    matched=abs(diff)<=.05 and all(.45<=v['overlap']<=.55 for v in summary.values())
    summary.update(overlap_difference=diff,matched=matched,
                   full_case=bool(f['HS58']['formal'] and summary['HS58']['all_scientific_criteria'] and matched),
                   holdout_lock_sha256=digest(LOCK))
    asjson(Path('results/heldout.json'),summary)
    print(summary,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='compare':compare()
    else:record(sys.argv[1])
