"""Independent check of coordinate conventions against the 100,000-site public propensities."""
from external import hs_load
from pilot import csvout,write_json
from pathlib import Path
import zipfile,io,numpy as np,json
def main():
    root=Path('data/HSpub')
    audit=json.loads((root/'audit.json').read_text())
    assert audit['seeds']==audit['unique_seeds']==50
    base='DATA_PACKAGE/DATA/data_HS_pf_0.58_N_100000/'
    with zipfile.ZipFile('data/DATA_PACKAGE.zip')as z:
        target=base+'DATA/run_1001/meandistdata_fcofm.dat'
        with z.open(target) as f:given=np.loadtxt(f)
        times=audit['times']
        print(given.shape,times,flush=True)
        if given.shape==(30,100001):
            np.testing.assert_allclose(given[:,0],times,atol=1.e-6)
            given=given[:,1:]
        assert given.shape==(30,100000)
        for i in range(1,51):
            p=base+f'data_propensity/run_1001/Prun{i}_fcom/mdSingle_logtime.c'
            src=z.read(p)
            assert all(q in src for q in [b'boxestraveledx',b'boxestraveledy',b'boxestraveledz'])
    rows=[]
    for t in (1,10000,100000):
        x,z,L,u,_=hs_load(t)
        gt=given[times.index(t)]
        mean=np.linalg.norm(u,axis=2).mean(0)
        nom=np.linalg.norm(u-u.mean(axis=1,keepdims=True),axis=2).mean(0)
        q=np.corrcoef(gt,mean)[0,1]
        s=dict(lag=t,n=len(gt),panel_mean=mean.mean(),source_mean=gt.mean(),max_abs_error=max(abs(gt-mean)),
            max_abs_error_without_COM=max(abs(gt-nom)),coefficient=q,com_norm=np.linalg.norm(u.mean(1),axis=1).max(),
            positions_crossing=(((x+u)>L)|((x+u)<0)).any(-1).sum(),overlap=(np.linalg.norm(u,axis=-1)<=.30).mean())
        rows.append(s)
        print(s,flush=True)
    csvout(root/'propensity-check.csv',rows)
    assert min(r['coefficient']for r in rows)>.99999 and max(r['max_abs_error']for r in rows)<1.e-4
if __name__=='__main__':main()
