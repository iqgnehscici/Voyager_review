"""One extra diagnostic at nearly matched cell occupancy, same public starting structure."""
from external import *
from release import getlag
from pilot import write_json
import math
def run():
    root=Path('data/HSpub')
    audit=json.loads((root/'audit.json').read_text())
    times=audit['times'];target=getlag(.58)
    t=min([s for s in times if s>0], key=lambda s:(abs(np.log(s/target)),s))
    key=f'{t:g}'
    record=Path('locks/HSpub-nearest.json')
    if record.exists():assert json.loads(record.read_text())['lag']==t
    else:asjson(record,dict(utc=now(),target=target,lag=t,times=times,ratio=t/target,grid=11))
    folder=root/key;folder.mkdir(exist_ok=True)
    with zipfile.ZipFile('data/DATA_PACKAGE.zip')as archive:
        names=archive.namelist()
        base='DATA_PACKAGE/DATA/data_HS_pf_0.58_N_100000/'
        with np.load(root/'base.npz') as f:x,z,L=f['x'],f['types'],float(f['box'])
        for j in range(1,51):
            p=folder/f'{j:02}.npy'
            if p.exists():continue
            start=base+f'data_propensity/run_1001/Prun{j}_fcom/snapshots/mov.'
            choices=[q for q in names if q.startswith(start) and q.endswith(f'.t{t:.2f}.sph')]
            assert len(choices)==1
            with archive.open(choices[0])as f:y,ty,b=parse_snapshot(f,len(x))
            assert b==L and np.array_equal(z,ty)
            np.save(p,y-x)
        with archive.open(base+'DATA/run_1001/meandistdata_fcofm.dat')as f:reference=np.loadtxt(f)[times.index(t)]
    if reference.size==len(x)+1:
        assert abs(reference[0]-t)<1.e-6
        reference=reference[1:]
    assert reference.size==len(x)
    u=hs_load(key)[3]
    dist=np.linalg.norm(u,axis=2)
    err=max(abs(dist.mean(0)-reference))
    assert err<1.e-6
    c=k.cells_at(x,L,11);G=average_graph(x,L,nn=12)
    meta=dict(utc=now(),public_time=t,fresh_time=target,grid=11,sites=len(z),launches=len(u),
             mean_occupancy=len(z)/(11**3),overlap=(dist<=.30).mean(),max_propensity_error=err)
    print(meta,flush=True)
    dest=Path('results/HSpub/nearest');dest.mkdir(exist_ok=True)
    write_json(dest/'info.json',meta)
    pilot('HSpub','nearest',1001,x,z,L,u,t,c,G)
    report('HSpub','nearest',[1001])
if __name__=='__main__':run()
