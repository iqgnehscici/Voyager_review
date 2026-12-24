"""Record model choices before the descriptive prediction on official 2D test files."""
import sys,json,hashlib
from pathlib import Path
from prepare import digest,asjson,now
def freeze(tag):
    case=Path('models',tag)
    path=Path('locks',tag+'-model.json')
    data=json.loads((case/'fit.json').read_text());t=tag[2:]
    assert tag in ('GB23','GB30')
    n=300 if t=='23' else 3000
    assert data['train']==[['train',i] for i in range(1,int(.4*n)+1)]
    assert data['val']==[['val',i]for i in range(int(.4*n)+1,n//2+1)]
    assert data['sha256']==digest(case/f"seed{data['best']}.pt")
    assert data['loss'].index(min(data['loss']))==data['best']
    hashes={str(q):digest(q) for q in [case/'fit.json',case/'dependence.json',case/f"seed{data['best']}.pt",Path('data/GB',t,'manifest.csv'),
          Path('results',tag,'val','screens.json')]+[Path('src',k+'.py') for k in ('assess','copula','train','flow','graph','measure','decisions')]}
    if path.exists():
        assert hashes==json.loads(path.read_text())['hashes']
    else:
        assert not (Path('results',tag,'test')).exists()
        asjson(path,dict(utc=now(),hashes=hashes,test=[n//2+1,n],observed_archive=True,
            use='Descriptive comparison using the same 2D starts as the archive check. No tuning on the latter.'))
    print(tag,'frozen for descriptive comparison',data['best'],data['sha256'],flush=True)
if __name__=='__main__':freeze(sys.argv[1])
