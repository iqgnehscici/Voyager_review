"""Optional cold fetch of the 12 G0 format files required by glass_io.py."""
from pathlib import Path
from glass_inputs import public,entry,checked,TEMPS
import subprocess
p=Path('data/KAmeta')
p.mkdir(exist_ok=True,parents=True)
for t in TEMPS:
    for k in (1,2,3):
        e=entry(t,k)
        assert e['name']==f'public_dataset/temperature_{t}/train/aggregated_data_{k}.pickle'
        q=p/f'T{t}_{k}.bin'
        b=q.read_bytes() if q.is_file() else subprocess.check_output(['curl','-fsS','--max-time','180','--retry','2','--max-filesize','40500000',public+e['name']])
        checked(b,e)
        if not q.is_file():q.write_bytes(b)
        print(t,k,len(b))
