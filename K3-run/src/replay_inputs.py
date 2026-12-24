"""Copy only the dependencies used in this reanalysis from the provided replay pack."""
import hashlib,zipfile,sys,json
from pathlib import Path
import platform
needed=[
    'code/glass_io.py','code/ka_verlet.cpp','audit/rank_outputs.json',
    'checks/KA_G6starts.json','checks/rank_geometry.json',
    'checks/G8_names.json','checks/reserved_receipt.json','checks/G10_names.json','checks/duo_receipt.json',
    'results/reserved/inference.json','results/KA/inputs_G1.json',
    'results/duo/start.csv','results/reserved/T044.npz','results/reserved/T056.npz',
    'results/ranks/T04685.npz','results/ranks/T056.npz'
]
def run(archive):
    z=zipfile.ZipFile(archive)
    prefix='Voyager-R2-Replay/'
    expect={s.split('  ',1)[1]:s[:64]for s in z.read(prefix+'CONTENTS.sha256').decode().splitlines() if '  ' in s}
    stats={}
    for name in needed:
        b=z.read(prefix+name)
        value=hashlib.sha256(b).hexdigest()
        assert expect[name]==value
        p=Path('data/replay')/name
        if p.exists():assert p.read_bytes()==b
        else:
            p.parent.mkdir(exist_ok=True,parents=True)
            p.write_bytes(b)
        stats[name]=value
    Path('locks').mkdir(exist_ok=True);Path('results').mkdir(exist_ok=True)
    Path('locks/replay-dependencies.json').write_text(json.dumps(stats,indent=2))
    print('Replay dependencies verified',len(stats))
if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else '../Voyager-R2-Replay.zip')
