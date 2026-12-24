"""Local response-free lock for the ordered test roster, algorithms, models, design and analysis choices."""
import csv,sys,json
from pathlib import Path
from prepare import digest,asjson,now,hsdir,seed
import k3_tools as k
from release import getlag
from cross_audit import read,unique
from train import roster

LOCK=Path('locks/confirmatory.json')
def obj(f):return json.loads(Path(f).read_text())
def design(tag,n):
    path=Path('results',tag)
    review=obj(path/'design/order-check.json')
    assert review['equal'] and review['records']==168 and review['studies']==2000
    assert review['digest']==digest(path/'design/power.csv') and review['code_sha']==digest('src/power.py')
    vals=read(path/'design/power.csv')
    ids=[40,80,120,160]
    assert n in ids and {int(v['n']) for v in vals}==set(ids)
    assert {int(v['studies']) for v in vals}=={2000}
    assert {v['stress']for v in vals}=={'base','signal','dispersion'}
    power={v['claim']:float(v['rate'])for v in vals if v['stress']=='base'and int(v['n'])==n}
    assert {'raw','group','E2','E4','physics','L','transfer'}<=power.keys()
    checks=read(path/'design/controls.csv')
    assert {int(v['n']) for v in checks}==set(ids)
    assert {int(v['studies']) for v in checks}=={2000}
    a=obj(path/'val/decision.json')
    q=obj(path/'numerics/comparison.json')
    vl=obj(path/'val/limits.json')['overlap']
    gates=dict(power=power['raw']>=.9 and power['physics']>=.8,
               calibration_PSL=a['screen_PSL'],calibration_waves=a['screen_waves'],
               queue_review=not q['further_review'],overlap=.45<=vl<=.55)
    # The 0.55 sample remains descriptive even if every gate passes.
    return dict(power=power,gates=gates,formal=tag=='HS58' and all(gates.values()),validation_overlap=vl)

def preflight(tag,n):
    e=int(tag[2:])/100
    folder=Path('results',tag)
    model=Path('models',tag)
    assert not list(Path('data/HS',tag[2:],'test').glob('*/nve/*.npz'))
    assert not list(Path('data/HS',tag[2:],'test').glob('*/alt/*.npz'))
    assert not list((folder/'test').glob('test-*.json'))
    start=read(folder/'quality/test-starts.csv')
    assert len(start)==n and {r['role']for r in start}=={'test'}
    assert [int(v['id']) for v in start]==list(range(n))
    assert max(float(r['condition_max'])for r in start)<1.e8
    assert all(float(r['M'])>float(r['a1']) and float(r['M_group'])>float(r['a1_group']) for r in start)
    for i,row in enumerate(start):
        assert digest(hsdir(e,'test',i)/'start.npz')==row['geometry_SHA']
        assert int(row['growth_seed'])==seed('HS',e,'test',i,'grow')%(2**32-1)+1
    modelinfo=obj(model/'fit.json');choice=obj(model/'choice.json')
    assert modelinfo['tag']==tag and len(modelinfo['train'])==64 and len(modelinfo['val'])==16
    assert list(map(tuple,modelinfo['train']))==roster(tag,'train')
    assert list(map(tuple,modelinfo['val']))==roster(tag,'val')
    assert all(r!='test'for r,i in modelinfo['train']+modelinfo['val'])
    sha=digest(model/f"seed{modelinfo['best']}.pt")
    assert sha==modelinfo['sha256']==choice['sha256']
    protected=[model/p for p in ['fit.json','choice.json','candidate-scores.csv','dependence.json',f"seed{modelinfo['best']}.pt"]]
    protected.extend([folder/p for p in ['quality/test-starts.csv','design/power.csv','design/controls.csv','design/order-check.json',
         'numerics/comparison.json','val/decision.json','val/screens.json','val/limits.json','draw-count.csv']])
    manifest={q.as_posix():digest(q)for q in protected}
    geo={k:max(float(r[k])for r in start)for k in ['a1','B_D','a1_group','B_D_group','condition_max']}
    out=dict(n=n,ids=list(range(n)),model_sha=sha,dependence_sha=digest(model/'dependence.json'),
             geometry=geo,lag=getlag(e),protected=manifest,**design(tag,n))
    return out,start

def freeze(n58,n55,late58,why):
    assert not LOCK.exists() and len(why.strip())>=10
    assert 0<=late58<=n58
    data={};rosterrows=read('results/integrity/training-preparations.csv')
    for tag,n in [('HS58',n58),('HS55',n55)]:
        data[tag],test=preflight(tag,n)
        data[tag]['late_ids']=list(range(late58 if tag=='HS58' else n))
        rosterrows.extend(test)
    for key in ('growth_seed','growth_hash','start_hash','geometry_SHA'):unique(rosterrows,key)
    protected=sorted([p for p in Path('src').iterdir() if p.suffix in ['.py','.c','.cpp']])
    protected.extend(sorted(p for p in Path('locks').iterdir()if p.is_file() and p.suffix in ('.md','.json','.txt')))
    protected.extend([Path('env',p) for p in ['hs.dll','order.dll','cages.dll']])
    protected.extend([Path('env/grow4700.exe'),Path('results/HS4700/growth.csv')])
    protected.append(Path('results/integrity/training.json'))
    manifest={q.as_posix():digest(q) for q in protected}
    data.update(utc=now(),basis=why,manifest=manifest,tools_sha=digest(k.__file__),
         streams='seed(HS, eta, test, id, production, launch) with root 231223',
         launches=24,draws=256,synthetic_disjoint_pairs=128,bootstrap=20000,bootstrap_seed=231208,
         matchings=32,matching_seed=231207,permutations=9999,primary='HS58',one_sided_alpha=.01,
         protocol='locks/00-Plan.md',delay_charge='development only, one frozen lag per state',
         stage='each mean overlap in [.45,.55] and difference at most .05',
         if_inadequate='Only a prospective exploratory evaluation is possible for the entire five-claim package. Report the exclusions separately.')
    asjson(LOCK,data)
    print('LOCK',data['utc'],digest(LOCK),flush=True)
    verify()
def verify():
    f=obj(LOCK)
    assert digest(k.__file__)==f['tools_sha']
    for manifest in (f['manifest'],f['HS55']['protected'],f['HS58']['protected']):
        for q,val in manifest.items():
            assert digest(q)==val,('file changed since lock',q)
    for tag in ('HS58','HS55'):
        print(tag,'n',f[tag]['n'],'full family eligible',f[tag]['formal'],'screen',f[tag]['gates'],'lag',f[tag]['lag'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='verify':verify()
    else:freeze(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),' '.join(sys.argv[4:]))
