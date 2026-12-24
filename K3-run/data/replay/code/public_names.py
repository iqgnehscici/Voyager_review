"""Sample T49 names from the archived listings, without reading trajectories."""
import json,hashlib
from pathlib import Path
from glass_io import entry,np
from public_ranks import previous
def roster():
    rows=[]
    old=previous()
    for t in ['044','056']:
        used={s['ID'] for s in old if s['T']==t}
        assert len(used)==40
        rand=np.random.Generator(np.random.PCG64([621490,int(t)]))
        for h in range(40):
            lo=10001+10*h
            pool=sorted(set(range(lo,lo+10))-used)
            assert len(pool)==9
            idx=pool[int(rand.integers(9))]
            rows.append(dict(T=t,id=idx,item=entry(t,idx)))
    return rows
if __name__=='__main__':
    content=(json.dumps(roster(),sort_keys=True,indent=2)+'\n').encode('utf-8')
    name=Path('checks/G8_names.json')
    if name.exists():assert name.read_bytes()==content
    else:name.write_bytes(content)
    print(len(json.loads(content)),len(content),hashlib.sha256(content).hexdigest())

