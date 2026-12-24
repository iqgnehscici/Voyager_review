"""Bounded reads to inspect the hard-sphere driver and one public preparation before full download."""
import sys,zipfile,pathlib
sys.path.insert(0,'../K3-study')
from check_provenance import Remote
d=pathlib.Path('data/hs-source')
d.mkdir(exist_ok=True)
archive=pathlib.Path('data/DATA_PACKAGE.zip')
z=zipfile.ZipFile(archive if archive.stat().st_size==7328988003 else Remote('https://zenodo.org/records/16947949/files/DATA_PACKAGE.zip',7328988003))
files=[n for n in z.namelist() if 'DATA_PACKAGE/CODES/code_EDMD/' in n and n.endswith(('.c','.h','Makefile'))]
files+=['DATA_PACKAGE/DATA/data_HS_pf_0.58_N_2000/DATA/run_1001/'+k for k in ['snap.sph','writetimes.dat']]
for n in files:
    p=d/pathlib.Path(n).name
    if not p.exists():
        print(n,flush=True)
        p.write_bytes(z.read(n))
