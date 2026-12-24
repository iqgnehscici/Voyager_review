"""Additional pre-score cross-check. Use G1 retained positions for a direct collision check."""
from pathlib import Path
import json,hashlib
import numpy as np
prior=Path('checks/duo_G1_positions.json')
if not prior.is_file():
    rows=json.loads(Path('results/KA/inputs_G1.json').read_text())
    positions={}
    for item in rows:
        fn=Path('data/hits')/('G1_T%s_%s.npz'%(item['T'],item['ID']))
        assert hashlib.sha256(fn.read_bytes()).hexdigest()==item['reduction_sha256']
        with np.load(fn,allow_pickle=False) as f:
            positions[fn.name]=hashlib.sha256(np.ascontiguousarray(f['x'],float).tobytes()).hexdigest()
    assert len(positions)==160
    prior.write_text(json.dumps(positions,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':
    g1=set(json.loads(prior.read_text()).values())
    others={e['sha_initial'] for tag in ('reserved','address') for e in json.loads(Path('checks/'+tag+'_receipt.json').read_text())}
    if not Path('checks/duo_receipt.json').is_file():
        print('G1',len(g1),'G8,9',len(others));raise SystemExit()
    duo=json.loads(Path('checks/duo_receipt.json').read_text())
    current={e['sha_initial'] for e in duo}
    assert len(current)==64 and not current&(g1|others)
    print('G1/G8/G9 vs G10 zero start intersections')
    for t in ['044','056']:
        d=[a for a in duo if a['T']==t]
        print(t,len(d),sum(x['size'] for x in d),sum(x['wrapped'] for x in d),'wraps of',4096*30*len(d))
        for f in ['ties','ties_speed','t','j','L','ksd','comspeed_max','minsep']:
            v=np.array([x[f] for x in d])
            print(f,min(v),np.median(v),max(v),'sum',sum(v))

