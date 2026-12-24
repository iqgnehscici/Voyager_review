"""Extra provenance check, added after the lock. Does not calculate a rank statistic.
Run 'save' after auditing 3-frame HS58 test, before appending any 4th frame.
Run 'compare' after all 4-frame audits. Run 'raw' to verify the released data.
"""
import csv, hashlib, json, sys
from pathlib import Path
import numpy as np
P=Path('results/integrity')
C=P/'three-frames'
parts={'dev-nve':288,'train-nve':624,'val-nve':384,'val-alt':192,'test-nve':1920}
def read(p):
    with Path(p).open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))
def h(x):
    return hashlib.sha256(x.read_bytes() if isinstance(x,Path) else x.tobytes()).hexdigest()
def save():
    C.mkdir(exist_ok=True,parents=True)
    stamp={}
    for part,n in parts.items():
        for ext in ('csv','json'):
            p=Path('results/HS58/quality')/(part+'.'+ext)
            q=C/p.name
            if ext=='csv':
                rows=read(p)
                assert len(rows)==n and all(not v.get('late_overlap')and v['response_sha']==v['primary_sha'] for v in rows)
            if q.exists():assert h(q)==h(p)
            else:q.write_bytes(p.read_bytes())
            stamp[q.name]=h(q)
    (C/'index.json').write_text(json.dumps(stamp,indent=2)+'\n')
    print('Three frames recorded for',sum(parts.values()),'dense integrations including paired checks.',flush=True)
def compare():
    for name,dig in json.loads((C/'index.json').read_text()).items():assert h(C/name)==dig
    hist=[]
    for part,n in parts.items():
        before=read(C/(part+'.csv'))
        after=read(Path('results/HS58/quality')/(part+'.csv'))
        assert len(before)==len(after)==n
        for a,b in zip(before,after):
            assert a['file_sha']==b['checkpoint_sha'] and b.get('late_overlap')
            assert a['response_sha']==b['primary_sha']
            for k0 in ('id','role','arm','eta','launch','velocity_seed','velocity_sha','primary_sha','endpoint_gap',
                       *[k for k in a if k.startswith(('early_','middle_','main_'))]):
                assert a[k0]==b[k0],(part,a['id'],a['launch'],k0)
        hist.append(dict(arm=part,unchanged=n))
    result=dict(sha256_three_frames=h(C/'index.json'),unchanged=sum(q['unchanged']for q in hist),strata=hist)
    print(result,flush=True)
    (P/'four-frames.json').write_text(json.dumps(result,indent=2)+'\n')
def raw():
    """Tie primary observations delivered to the NumPy checker to the full release."""
    resume=P/'resumed.json'
    if resume.is_file():
        recorded=json.loads(resume.read_text())
        assert len(recorded['thermal'])==16 and recorded['completed_late']==157
        for sid,meta in recorded['thermal'].items():
            d=Path('data/HS/58/size4700')/sid
            with np.load(d/'nvt.npz',allow_pickle=False)as f:
                steps=f['stats']
                assert steps.shape==(200,9) and steps[-1,0]==100000
                n=meta['n']
                assert steps[n-1,0]==meta['t'] and h(steps[:n])==meta['sha'],sid
        print('All 16 larger-system histories contain their exact pre-pause prefixes.')
    checks=0;observations=0;his={}
    for row in read(P/'complete-preparations.csv')+read('results/HS4700/preparations.csv'):
        d='58' if 'eta' not in row else row['eta'].split('.')[1]
        key=(d,row.get('role','size4700'),int(row['id']))
        loc=Path('data/HS')/key[0]/key[1]/f'{key[2]:03}'
        assert h(loc/'start.npz')==row['geometry_SHA'] and h(loc/'last.sph')==row['growth_hash']
        assert key not in his
        his[key]=loc
    assert len(his)==336
    for row in read(P/'complete-velocity-manifest.csv')+read('results/HS4700/launches.csv'):
        d=row['eta'].split('.')[1]
        role=row['role']; idx=int(row['id']); j=int(row['launch'])
        loc=his[d,role,idx]
        path=loc/(f'cal{j}.npz' if row['arm']=='cal' else f"{row['arm']}/{j:02}.npz")
        assert h(path)==row['file_sha'],path
        with np.load(path,allow_pickle=False) as f:
            assert h(f['v'])==row['velocity_sha']
            if row['arm']!='cal':
                u=f['u']
                assert h(u)==row['response_sha'] and h(u[:3])==row['primary_sha']
                assert len(u)==(3 if role=='size4700' else 4)
                if role=='test':
                    panel=Path(f'results/review/HS{d}-test/all/structure-{idx:03}.npz')
                    with np.load(panel,allow_pickle=False) as saved:
                        assert float(saved['t'])==f['times'][2]
                        np.testing.assert_array_equal(saved['u'][j],u[2])
                        if j==0:
                            with np.load(loc/'start.npz',allow_pickle=False) as start:
                                for k,x in [('L','box'),('x','x'),('z','types')]:
                                    np.testing.assert_array_equal(saved[k],start[x])
                    observations+=1
            checks+=1
    parent=0;continuation=0
    for row in read('results/age/launches.csv'):
        i=int(row['id']);j=int(row['launch'])
        if int(row['age'])==100000:
            path=his['58','dev',i]/f'nve/{j:02}.npz'
            parent+=1
        else:
            path=Path(f'data/age/58/dev/{i:03}/{j:02}.npz')
            assert h(path)==row['sha256']
            continuation+=1
        with np.load(path,allow_pickle=False) as f:
            if int(row['age'])==100000:assert str(f['checkpoint_hash'])==row['sha256']
            assert h(f['v'])==row['velocity'] and h(f['u'][2])==row['primary']
    assert (observations,checks,parent,continuation)==(3840,7248,288,288)
    print('Unchanged production, calibration and paired solver files',checks)
    print('Matched review vectors',observations,'age pairs',parent)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    for arg in sys.argv[1:]:{'save':save,'compare':compare,'raw':raw}[arg]()
