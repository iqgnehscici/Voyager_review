"""Transparent scenario costs, no target data. All estimates in aggregate worker-hours."""
import math,sys,json,csv
from pathlib import Path
import numpy as np
from datetime import datetime,timezone
from pilot import csvout

def read(p):
    with Path(p).open()as f:return list(csv.DictReader(f))
def starts(tag,role,first,end):
    left=0
    for i in range(first,end):
        d=Path('data/HS',tag,role,f'{i:03}')
        total=100000 if tag=='58'else 5000
        if (d/'start.npz').exists():continue
        left+=total-max([0]+[int(q.stem.split('_')[-1]) for q in d.glob('block_*.json')])
    return left

def lengths(tag,role,mode,first,end,k):
    records=[]
    for i in range(first,end):
        d=Path('data/HS',tag,role,f'{i:03}',mode)
        for j in range(k):
            f=d/f'{j:02}.npz'
            if not f.exists():records.append(0);continue
            # Read the observation count only. The predicted and measured responses stay closed.
            with np.load(f)as buf:records.append(len(buf['times']))
    return np.array(records)

def scenario(now,tag,eta=58):
    q=Path('results/HS58/quality')
    tot=read(q/'dev-cal.csv');sec=float(np.median([float(v['seconds'])/float(v['duration'])for v in tot]))
    scale=sec
    inv=Path('results/horizon.json')
    bi=json.loads(inv.read_text())
    scalar=(bi[1]['elapsed']/bi[1]['t'])/(bi[0]['elapsed']/bi[0]['t'])
    tend=datetime(2026,12,24,20,56,15,tzinfo=timezone.utc)
    rem=(tend-now).total_seconds()/3600.
    hours=rem*24
    star=json.loads(Path('locks/eta58-lag.json').read_text())['tstar']
    lead=500*math.ceil(star/500);tail=3*star-lead
    rows=[]
    for n in (40,80,120,160):
        units={};horizons={}
        for role,mode,first,end,ell in [('dev','nve',0,12,24),('train','nve',12,64,12),('val','nve',0,16,24),
                                       ('val','alt',0,8,24),('test','nve',0,n,24)]:
            if mode=='nve':units[role]=starts('58',role,first,end)
            lens=lengths('58',role,mode,first,end,ell)
            horizons[(role,mode)]=lens
        left_nvt=sum(units.values());left_alt=0;left_nve=0
        for (r,m),lens in horizons.items():
            if m=='alt':left_alt+=np.sum(lens==0)*lead
            else:left_nve+=np.sum(lens==0)*lead
        for choice in ['primary','main_test','plus_pairs','plus_development','full']:
            cost=0;alt=0
            for (r,m),lens in horizons.items():
                todo=np.sum(lens<4)
                if choice=='full':pass
                elif r=='test' and choice!='primary':pass
                elif r=='val' and choice in ('plus_pairs','plus_development'):todo=np.sum(lens[:192]<4)
                elif r=='dev' and choice=='plus_development':pass
                else:continue
                if m=='alt':alt+=tail*todo
                else:cost+=tail*todo
            hh=(left_nve+cost+scalar*(left_alt+alt))*scale/3600.
            nvth=left_nvt*scale*1.035/3600.
            total=hh+nvth
            rows.append(dict(utc=now.isoformat(timespec='seconds'),state=eta,n=n,schedule=choice,median_seconds_per_unit=scale,
             estimated_scalar_factor=scalar,remaining_thermal_units=left_nvt,remaining_primary_vector_units=left_nve,
             remaining_primary_scalar_units=left_alt,remaining_late_vector_units=round(cost,2),remaining_late_scalar_units=round(alt,2),
             dense_NVT_worker_hours=nvth,dense_NVE_worker_hours=hh,dense_worker_hours=total,
             at_24_wall_hours=total/24,at_22_wall_hours=total/22,wall_remaining=rem,
             other_work_allowance_at24=hours-total))
        print(n,'remaining worker hours by schedule',[(r['schedule'],round(r['dense_worker_hours'],1))for r in rows[-5:]],flush=True)
    print('available hours under ideal full concurrency',round(hours,2),'excluding deductions for warm state, training, analysis, idle and system load')
    path=Path('results/budgets');path.mkdir(exist_ok=True)
    csvout(path/(tag+'.csv'),rows)
if __name__=='__main__':scenario(datetime.now(timezone.utc),sys.argv[1])
