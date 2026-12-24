"""Preparation and launch identity audit across both states, with the explicit numerical pairing."""
import csv,json,sys
import numpy as np
from pathlib import Path
from prepare import hsdir,digest,asjson,now,seed
from pilot import csvout

def read(p):
    with Path(p).open(encoding='utf8') as f:return list(csv.DictReader(f))
def unique(rows,key):
    data=[r[key]for r in rows]
    assert len(data)==len(set(data)),key
    return len(data)
def audit(final=True):
    structures=[];trajectories=[];paired=[];steps=[];dirs=[]
    for tag in ['HS55','HS58']:
        root=Path('results',tag,'quality')
        e=int(tag[2:])/100
        panel=[('dev',0,12),('train',12,64),('val',0,16)]
        if final:
            m=json.loads(Path('locks/confirmatory.json').read_text())[tag]['n']
            panel.append(('test',0,m))
        for r,start,end in panel:
            items=read(root/f'{r}-starts.csv')
            assert len(items)==end-start
            for i,row in enumerate(items,start):
                d=hsdir(e,r,i)
                assert row['geometry_SHA']==digest(d/'start.npz') and int(row['id'])==i
                assert int(row['growth_seed'])==seed('HS',e,r,i,'grow')%(2**32-1)+1
                assert float(row['eta'])==e and row['role']==r
                dirs.append(d)
                steps.append(seed('HS',e,r,i,'nvt-init'))
                steps.extend(seed('HS',e,r,i,'nvt',j)for j in range(200 if tag=='HS58'else 100))
            structures.extend(items)
            for arm in (['nve','cal'] if r=='dev'else ['nve','alt']if r=='val' else ['nve']):
                records=read(root/f'{r}-{arm}.csv')
                count=12 if r=='train' else 2 if arm=='cal'else 24
                assert len(records)==count*(8 if arm=='alt'else end-start)
                if r=='test':
                    expected=json.loads(Path('locks/confirmatory.json').read_text())[tag]['late_ids']
                    assert sorted(set(int(x['id'])for x in records if x.get('late_overlap')))==expected
                for j,q in enumerate(records):
                    assert float(q['eta'])==e and q['role']==r and q['arm']==arm and (int(q['id']),int(q['launch']))==(start+j//count,j%count)
                    assert seed('HS',e,r,int(q['id']),'calibration' if arm=='cal'else 'production',int(q['launch']))==int(q['velocity_seed'])
                (paired if arm=='alt'else trajectories).extend(records)
    for key in ('start_hash','growth_hash','growth_seed','geometry_SHA'):
        unique(structures,key)
    for key in ('velocity_sha','velocity_seed','file_sha'):
        unique(trajectories,key)
    unique([v for v in trajectories if v['arm']!='cal'],'response_sha')
    unique([v for v in trajectories if v['arm']!='cal'],'primary_sha')
    unique(paired,'velocity_sha')
    allkeys=steps+[int(t['velocity_seed']) for t in trajectories]
    assert len(set(allkeys))==len(allkeys)
    age_keys=[]
    if final:
        aging=Path('results/age')
        age_keys=[int(r['key'])for r in read(aging/'thermostat-keys.csv')]
        assert len(age_keys)==2400 and len(set(allkeys+age_keys))==len(allkeys)+len(age_keys)
        ac=read(aging/'launches.csv')
        assert len(ac)==576
        avel={(int(r['id']),int(r['launch'])):r['velocity_sha']for r in trajectories
              if r['eta']=='0.58' and r['role']=='dev' and r['arm']=='nve'}
        assert len(avel)==288
        for r in ac:assert r['velocity']==avel[int(r['id']),int(r['launch'])]
    ref={(v['eta'],v['id'],v['launch']):v for v in trajectories if v['role']=='val'}
    for x in paired:
        q=ref[x['eta'],x['id'],x['launch']]
        assert all(q[k]==x[k]for k in ('velocity_sha','velocity_seed','duration'))
    out=Path('results/integrity');out.mkdir(exist_ok=True)
    sfx='complete'if final else 'training'
    csvout(out/f'{sfx}-preparations.csv',structures)
    csvout(out/f'{sfx}-velocity-manifest.csv',trajectories+paired)
    def total(arr,key):return sum(float(x[key]) for x in arr)
    result=dict(utc=now(),phase=sfx,structures=len(structures),streams=len(allkeys),init_and_thermostat_keys=len(steps),
        calibration=sum(v['arm']=='cal' for v in trajectories),unique_launches_including_calibration=len(trajectories),
        numerical_pairs=len(paired),NVT_collisions=int(total(structures,'NVT_events')),NVE_collisions=int(total(trajectories+paired,'events')),
        NVT_wall_task_hours=total(structures,'NVT_s')/3600,NVE_wall_task_hours=total(trajectories+paired,'seconds')/3600,
        worst_energy=max(float(v['energy_drift']) for v in trajectories+paired),worst_com=max(float(v['com_speed']) for v in trajectories+paired),
        separate_age_thermostat_keys=len(age_keys),separate_age_velocity_pairs=288 if age_keys else 0,
        manifest=[digest(out/f'{sfx}-{k}.csv') for k in ('preparations','velocity-manifest')])
    asjson(out/f'{sfx}.json',result)
    print(result,flush=True)
if __name__=='__main__':
    assert sys.argv[1]in ('training','complete')
    audit(sys.argv[1]=='complete')
