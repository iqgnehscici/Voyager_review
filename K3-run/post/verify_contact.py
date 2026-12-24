"""Check the contact lower bounds by NumPy all-pairs distances. No model or training.
With the review package: python post/verify_contact.py
With the vector package: python post/verify_contact.py --all
"""
from pathlib import Path
import csv,hashlib,sys,json
import numpy as np

def rows(p):
    with p.open(encoding='utf-8',newline='')as f:
        return list(csv.DictReader(f))

def close(a,b):
    np.testing.assert_allclose(float(a),float(b),atol=5e-10,rtol=2e-11)

def audit(p,z,L,est):
    n=len(p)
    # Enumerate each unordered pair once by its smaller ID in blocks, using periodic distances.
    edges=[]
    sites=set()
    y=p%L
    for start in range(0,n,96):
        s=slice(start,min(n,start+96))
        b=slice(start,n)
        dsq=0.
        for axis in y.T:
            gap=np.abs(axis[s,None]-axis[None,b])
            dsq=dsq+np.minimum(gap,L-gap)**2
        d=1-.075*z[s,None]-.075*z[None,b]-np.sqrt(dsq)-1e-6
        ii,jj=np.where(np.triu(d>0,1))
        edges.extend((-float(d[i,j]),start+int(i),start+int(j))for i,j in zip(ii,jj))
        sites.update(start+ii)
        sites.update(start+jj)
    assert len(edges)==int(est['pairs']) and len(sites)==int(est['affected'])
    used=set();bound=0.;forced=0
    for neg,i,j in sorted(edges):
        assert i<j and neg<0.
        if used.isdisjoint((i,j)):
            used.update((i,j))
            bound+=neg*neg/2
            forced+=neg<-.10
    assert len(used)==2*int(est['matched']) and forced==int(est['forced_above005'])
    close(bound,est['min_sse'])

def totals(sel,r):
    n=2000*len(sel)
    assert int(r['sites'])==n and int(r['endpoints'])==len(sel)
    assert sum(int(v['pairs'])>0 for v in sel)==int(r['illegal'])
    assert sum(int(v['matched'])for v in sel)==int(r['matching_pairs'])
    for key,target in [('any_overlap','affected'),('fraction_forced_above005','forced_above005')]:
        close(r[key],np.mean([int(v[target])for v in sel])/2000)
    mag,low=[np.sqrt(np.mean([float(v[k])for v in sel])/2000) for k in ['sum_sq_displacement','min_sse']]
    close(mag,r['rms_displacement']);close(low,r['rms_lower']);close(low/mag,r['relative_lower'])

def check(tag,full):
    dst=Path('results/contact')/tag
    resp=rows(dst/'endpoints.csv')
    table=rows(dst/'summary.csv')
    starts=rows(dst/'starts.csv')
    assert len(table)==2 and len(resp)==384 and len(starts)==16
    index={(q['arm'],int(q['id']),int(q['draw'])):q for q in resp}
    assert set(index)=={(a,i,j) for a in ['MD','L'] for i in range(8) for j in range(24)}
    for r in table+starts:
        sel=[q for q in resp if q['arm']==r['arm'] and ('id'not in r or r['id']==q['id'])]
        totals(sel,r)
    print(tag,'validated aggregate and per-structure bounds on',len(resp),'configurations.',flush=True)
    if not full:return
    hashes=json.loads((dst/'hashes.json').read_text())
    for i in range(8):
        p=Path('results/review')/(tag+'-contact')/f'validation-{i:02}.npz'
        assert hashlib.sha256(p.read_bytes()).hexdigest()==hashes[p.name]
        with np.load(p,allow_pickle=False)as f:
            x,z,L=f['x'],f['z'],float(f['L'])
            assert np.bincount(z).tolist()==[600,1400]
            for arm,key in [('MD','MD'),('L','prediction')]:
                a=f[key]
                assert a.shape==(24,2000,3)
                for j,v in enumerate(a):
                    row=index[arm,i,j]
                    close((v.astype(float)**2).sum(),row['sum_sq_displacement'])
                    audit(x+v,z,L,row)
        print(tag,'checked all pairs on 24 validation predictions and MD for',i,flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled.')
    for tag in ['HS58','HS55']:check(tag,'--all'in sys.argv[1:])
