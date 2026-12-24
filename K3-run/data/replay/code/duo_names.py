"""Only arithmetic on past rosters and the pinned public object listing."""
from pathlib import Path
import json, hashlib
from glass_io import np,entry
def roster():
    kept=[]
    files=[json.loads(Path('checks/'+i+'_names.json').read_text()) for i in ('G8','G9')]
    older=json.loads(Path('results/KA/inputs_G1.json').read_text())
    for temp in ('044','056'):
        used={int(r['ID']) for r in older if r['T']==temp}
        assert len(used)==40
        for pool in files:used.update(int(x['id']) for x in pool if x['T']==temp)
        assert len(used)==104
        rng=np.random.Generator(np.random.PCG64([621530,int(temp)]))
        for i in range(32):
            j=10001+10*i
            choices=sorted(set(range(j,j+10))-used)
            assert len(choices)==(7 if i<24 else 8)
            k=choices[int(rng.integers(len(choices)))]
            kept.append(dict(T=temp,id=k,item=entry(temp,k)))
    return kept
if __name__=='__main__':
    r=roster()
    assert all(not Path('data/public_ranks/T%s_%d.npz'%(d['T'],d['id'])).exists() for d in r)
    target=Path('checks/G10_names.json')
    b=(json.dumps(r,sort_keys=True,indent=2)+'\n').encode()
    if target.is_file():assert target.read_bytes()==b
    else:target.write_bytes(b)
    print(len(r),hashlib.sha256(b).hexdigest(),sum(int(d['item']['size']) for d in r))

