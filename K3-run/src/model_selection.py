"""Choose a single-site likelihood model before fitting dependence or opening holdouts."""
from train import experiment,roster,digest,asjson,now,fitted
from pathlib import Path
import json,shutil,sys
from pilot import csvout

def select(tag):
    assert tag in ['HS55','HS58']
    assert b'from precision import extended' in Path('src/graph.py').read_bytes()
    out=Path('models')/tag
    train=roster(tag,'train');val=roster(tag,'val')
    assert len(train)==64 and len(val)==16
    models=[];report=[]
    for pos,(name,setting) in enumerate([('short',True),('long','extended'),('none',False)]):
        folder=Path('models')/(tag+'-'+name)
        if not (folder/'fit.json').exists():
            assert not Path('locks/confirmatory.json').exists()
            experiment(tag,folder,train,val,setting,65,3)
        data=json.loads((folder/'fit.json').read_text())
        assert list(map(tuple,data['train']))==train and list(map(tuple,data['val']))==val
        assert data['auxiliary']==setting and data['tag']==tag and data['seeds']==3
        assert data['script_sha']=={q:digest('src/'+q+'.py')for q in ('train','graph','flow')}
        assert digest(folder/f"seed{data['best']}.pt")==data['sha256']
        for k,x in enumerate(data['loss']):
            p=folder/f'seed{k}.pt'
            j=json.loads(p.with_suffix('.json').read_text())
            assert j['sha256']==digest(p) and j['best']==x
            report.append(dict(candidate=name,eligible=pos<2,seed=k,validation_nll=x,epochs=len(j['history']),sha256=digest(p)))
        if pos<2:models.append((min(data['loss']),pos,name,folder,data))
    value,pos,name,folder,data=min(models)
    assert value==data['loss'][data['best']]
    out.mkdir(exist_ok=True)
    for row in report:row['selected']=(row['candidate']==name and row['seed']==data['best'])
    assert sum(r['selected']for r in report)==1
    for p in [*folder.glob('seed*.*'),folder/'fit.json']:
        dst=out/p.name
        if not dst.exists():shutil.copyfile(p,dst)
        assert digest(p)==digest(dst)
    csvout(out/'candidate-scores.csv',report)
    if not (out/'choice.json').exists():
        asjson(out/'choice.json',dict(created=now(),tag=tag,name=name,seed=data['best'],loss=value,
            sha256=data['sha256'],precision_sha=digest('src/precision.py'),cage_sha=digest('src/cages.cpp'),
            scores_sha=digest(out/'candidate-scores.csv'),lock_sha=digest('locks/14-cages.md')))
    assert json.loads((out/'choice.json').read_text())['sha256']==data['sha256']
    print(now(),tag,'chosen',name,data['best'],value,flush=True)
if __name__=='__main__':select(sys.argv[1])
