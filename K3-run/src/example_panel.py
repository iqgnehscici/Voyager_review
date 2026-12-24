"""Extract the fixed first structure's primary delay for an independent, lightweight replay."""
import json,sys
from pathlib import Path
from release import collect
from prepare import digest,asjson,now
import numpy as np
def example(tag,split,i=0,all_structures=False):
    assert tag in ('HS55','HS58') and split in ('pilot','test','val')
    d=Path('results',tag,split)
    role='dev' if split=='pilot' else split
    if split=='test':assert (d/'receipt.json').exists()
    stem=f'{role}-{i:04}'
    record=json.loads((d/(stem+'.json')).read_text())
    assert record['role']==role and record['id']==i
    x,z,L,u,t=collect(int(tag[2:])/100.,role,i,24)
    folder=Path('results','review',tag+'-'+split)
    if all_structures:folder=folder/'all'
    folder.mkdir(parents=True,exist_ok=True)
    arrays=dict(x=x,z=z,L=L,u=u,t=t,id=i)
    with np.load(d/(stem+'.npz')) as f:
        for row in record['rows']:
            if row['arm']!='MD':continue
            kind=row['view']
            for key in ('W','Q','D','hits'):
                k=kind+'_'+key
                if ('MD_'+k) in f:arrays[k]=f['MD_'+k]
            for key in ('a1','B_D','M','L1','rho','loss','retrieval'):
                if key in row:arrays[kind+'_'+key]=np.array(row[key])
    assert t==record['lag'] and x.shape==(2000,3) and len(u)==24
    name=folder/(f'structure-{i:03}.npz' if all_structures else 'structure-zero.npz')
    np.savez_compressed(name,**arrays)
    asjson(name.with_suffix('.json'),dict(utc=now(),set=tag,role=role,start=i,sha256=digest(name),
       vectors='All 24 unwrapped primary displacement vectors for the specified structure. Same data as primary tables.',
       parent=digest(d/(stem+'.npz')),layout='u[launch,site,axis], x[site,axis], z[site]. L is box length.'))
    print(name,name.stat().st_size,digest(name))
if __name__=='__main__':
    tag,split=sys.argv[1:3]
    example(tag,split)
    if '--all' in sys.argv[3:]:
        meta=json.loads(Path('results','review',tag+'-'+split,'source.json').read_text())
        for i in range(meta['starts']):example(tag,split,i,True)
