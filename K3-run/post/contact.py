"""Lower bounds on the size of a hard-core correction. No changes to any generator."""
from pathlib import Path
import hashlib, json, sys
import numpy as np
from scipy.spatial import cKDTree
from assignment_check import obtain, fitted, example, collect, csvout, verify, k, torch
from prepare import digest, now

def certificate(p,z,L):
    y=np.minimum(np.mod(p,L),np.nextafter(L,0.))
    i,j=cKDTree(y,boxsize=L).query_pairs(1.,output_type='ndarray').T
    dr=y[i]-y[j]
    dr-=L*np.rint(dr/L)
    delta=1.-.075*(z[i]+z[j])-np.linalg.norm(dr,axis=1)-1.e-6
    keep=delta>0
    i,j,delta=i[keep],j[keep],delta[keep]
    order=np.lexsort((j,i,-delta))
    matched=[]
    used=np.zeros(len(p),bool)
    for t in order:
        if not used[i[t]] and not used[j[t]]:
            used[i[t]]=used[j[t]]=True
            matched.append(t)
    take=delta[matched]
    assert used.sum()==2*len(take)
    return dict(pairs=len(i),affected=len(np.unique(np.r_[i,j])),matched=len(take),
        forced_above005=int((take>.10).sum()),min_sse=float(.5*(take@take)))

def aggregate(rows,count):
    den=len(rows)*count
    low=np.sqrt(sum(r['min_sse']for r in rows)/den)
    rms=np.sqrt(sum(r['sum_sq_displacement']for r in rows)/den)
    return dict(endpoints=len(rows),sites=den,illegal=sum(r['pairs']>0 for r in rows),
        any_overlap=sum(r['affected']for r in rows)/den,matching_pairs=sum(r['matched']for r in rows),
        rms_displacement=rms,rms_lower=low,relative_lower=low/rms,
        fraction_forced_above005=sum(r['forced_above005']for r in rows)/den)

@torch.no_grad()
def run(tag):
    assert tag in ('HS58','HS55')
    dst=Path('results/contact')/tag
    dst.mkdir(parents=True,exist_ok=True)
    panels=Path('results/review')/(tag+'-contact')
    panels.mkdir(parents=True,exist_ok=True)
    src=Path('models')/tag
    info,net=fitted(src)
    fit=json.loads((src/'dependence.json').read_text())
    rows=[];files={}
    for i in range(8):
        assert info['val'][i]==['val',i]
        x,z,L,u,t=collect(int(tag[2:])/100.,'val',i,24)
        law=net(example(x,z,L,None,next(net.parameters()).device,info['auxiliary']))
        target=obtain(law,fit,x,z,L,k.cells_at(x,L,3),tag,'val',i)['L']
        assignment=json.loads((Path('results/assignment')/tag/f'{i:02}.json').read_text())
        assert hashlib.sha256(target[:240].tobytes()).hexdigest()==assignment['target']
        assert hashlib.sha256(u.tobytes()).hexdigest()==assignment['MD']
        with np.load(f'results/{tag}/val/val-{i:04}.npz',allow_pickle=False)as f:
            np.testing.assert_array_equal(f['L_length'],np.linalg.norm(target,axis=-1).astype('f'))
        val=target[:24]
        panel=panels/f'validation-{i:02}.npz'
        np.savez_compressed(panel,x=x,z=z,L=L,t=t,MD=u,prediction=val)
        files[panel.name]=digest(panel)
        for arm,values in [('MD',u),('L',val)]:
            assert values.shape==(24,2000,3) and np.isfinite(values).all()
            for j,v in enumerate(values):
                c=certificate(x+v,z,L)
                rows.append(dict(id=i,arm=arm,draw=j,sum_sq_displacement=float((v.astype(float)**2).sum()),**c))
        print(now(),tag,'checked validation structure',i,flush=True)
    assert len(rows)==384 and len(files)==8
    (dst/'hashes.json').write_text(json.dumps(files,indent=2)+'\n',encoding='utf-8')
    csvout(dst/'endpoints.csv',rows)
    by=[];sums=[]
    for arm in ['MD','L']:
        ar=[r for r in rows if r['arm']==arm]
        for idx in range(8):
            sel=[r for r in ar if r['id']==idx]
            by.append(dict(arm=arm,id=idx,**aggregate(sel,2000)))
        sums.append(dict(arm=arm,**aggregate(ar,2000)))
    csvout(dst/'starts.csv',by)
    csvout(dst/'summary.csv',sums)
    print(tag,sums,flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled.')
    assert Path('results/heldout.json').exists()
    verify()
    for tag in sys.argv[1:]:run(tag)
