"""Compute-only planning from available calibration and cost logs. Does not select a lag."""
from release import crossing,hsdir,now
from pathlib import Path
import numpy as np
from pilot import csvout

def scenario():
    cals=[];timings=[]
    for i in range(12):
        for j in range(2):
            path=hsdir(.58,'dev',i)/f'cal{j}.npz'
            if path.exists():
                with np.load(path) as a:
                    times=a['times'];cals.append(a['curve'])
                    timings.append(a['elapsed']/times[-1])
    if not cals:return
    avg=np.mean(cals,axis=0);t=crossing(times,avg[:,0],.5);fs=crossing(times,avg[:,1],1/np.e)
    print(now(),'available calibration releases',len(cals),'provisional cost lag',t,'FsA',fs,'median sec/unit',np.median(timings),flush=True)
    if not t:return
    rows=[]
    for n in (40,80,120,160):
        total=0
        for r,k in [('dev',12),('train',52),('val',16),('test',n)]:
            folder=Path('data/HS/58',r)
            left=k-len(list(folder.glob('*/start.npz')))
            left_times=left*100000
            for d in folder.glob('*'):
                if not (d/'start.npz').exists() and int(d.name)<(64 if r=='train' else k):
                    left_times-=max([int(p.stem.split('_')[-1]) for p in d.glob('block_*.json')]+[0])
            launches=k*(12 if r=='train'else 24)-len(list(folder.glob('*/nve/*.npz')))
            alt=(192-len(list(folder.glob('*/alt/*.npz')))) if r=='val'else 0
            total+=left_times+3*t*(launches+alt*1.3)
        estimate=total*np.median(timings)/3600.
        rows.append(dict(n=n,work_in_time_units=total,task_hours=estimate,at20=estimate/20,at23=estimate/23))
        print(n,'dense task hours',round(estimate,2),'at 20 workers',round(estimate/20,3),'at 23 workers',round(estimate/23,3),flush=True)
if __name__=='__main__':scenario()
