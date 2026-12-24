"""Read-only progress, completed files only. No held-out endpoints."""
import numpy as np,os,time
from pathlib import Path
import datetime as dt
print(dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds'))
for f,s in [('DATA_PACKAGE.zip',7328988003),('GlassBench.zip',6042260027)]:
    p=Path('data')/f
    if p.exists() and p.stat().st_size!=s:print(f,int(p.stat().st_size/1e6),'MB',round(time.time()-p.stat().st_mtime),'sec since write')
for d in ('output','contract-on'):
    c=len(list(Path('data/G6',d).glob('*.npz')))
    if c!=800:print(d,c,end=' / ')
print()
for eta in ['55','58']:
    for role in ['dev','train','val','test']:
        path=Path('data/HS',eta,role)
        if not path.exists(): continue
        rows=[];starts=0;prod=0;alt=0;cal=0;timings=[]
        for v in sorted(path.iterdir()):
            if (v/'start.npz').exists():
                starts+=1
                prod+=len(list((v/'nve').glob('*.npz')))
                alt+=len(list((v/'alt').glob('*.npz')))
                if role=='dev':cal+=len(list(v.glob('cal*.npz')))
            elif (v/'nvt.npz').exists():
                files=sorted(v.glob('block_*.json'))
                times=[int(p.stem.split('_')[-1]) for p in files]
                rows.append(int(times[-1]/(1000 if eta=='58' else 50)) if times else 0)
                if len(times)>=2:
                    timings.append((files[-1].stat().st_mtime-files[-2].stat().st_mtime)/(times[-1]-times[-2]))
        print(eta,role,starts,'starts',prod,'launches',alt,'paired',cal,'cal',('percent '+str(rows)+' recent ms/unit '+str(round(np.median(timings)*1000,1) if timings else 'pending') if rows else ''))
for v in ['23','30']:
    p=Path('data/GB')/v
    if p.exists() and not (p/'audit.json').exists():print('GB',v,len(list(p.glob('*.npz'))))
