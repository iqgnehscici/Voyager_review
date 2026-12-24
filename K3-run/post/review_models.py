"""Recalculate the held-out adequacy screens from archived length draws and resolved shell powers.
Use NumPy only. Test predictions and their original acquisition are distinct from this check.
"""
import math, csv, sys, json, hashlib
from pathlib import Path
import numpy as np
def tab(p):
    with p.open(encoding='utf8',newline='')as f:return list(csv.DictReader(f))
def split():
    seed=int.from_bytes(hashlib.sha256(b'231223|split-half|24').digest()[:8],'little') or 1
    rng=np.random.default_rng(seed)
    return np.array([rng.permutation(24)for i in range(32)])
def center(a):
    return (a-a.mean(-1,keepdims=True)).ravel()
def corr(x,y):
    return np.dot(x,y)/(np.linalg.norm(x)*np.linalg.norm(y))
def verify(tag):
    path=Path('results')/tag/'test'
    files=sorted(path.glob('test-*.npz'))
    assert len(files)==80
    rec=json.loads((path/'receipt.json').read_text())
    assert rec['lock_sha']==hashlib.sha256(Path('locks/confirmatory.json').read_bytes()).hexdigest()
    for name,sha in rec['files'].items():
        assert hashlib.sha256((path/name).read_bytes()).hexdigest()==sha
    report=json.loads((path/'screens.json').read_text())
    expect={(r['arm'],int(r['species'])):r for r in tab(path/'marginals.csv')}
    sp={(r['arm'],int(r['n2'])):r for r in tab(path/'spectra.csv')}
    norms={};ceiling={};base={};time=split()
    grids=np.mgrid[-4:5,-4:5,-4:5]
    sq=(grids**2).sum(axis=0)
    n2,count=np.unique(sq[(sq>0)&(sq<=16)],return_counts=True)
    assert count.sum()==256
    for label in ('MD','P','S','L','vector','E2','E4'):
        lens=[[],[]];spectra=[]
        for i,f in enumerate(files):
            with np.load(f,allow_pickle=False)as a:
                z=a['z'];v=a[label+'_length']
                assert v.shape==((24 if label=='MD' else 256),2000)
                assert np.bincount(z).tolist()==[600,1400]
                for t in (0,1):lens[t].append(v[:,z==t])
                spectra.append(a[label+'_spec'])
                ns,m=np.unique(a['shells'],return_counts=True)
                np.testing.assert_array_equal(ns,n2);np.testing.assert_array_equal(m*2,count)
                if label=='MD':
                    ff=Path(f'results/review/{tag}-test/all/structure-{i:03}.npz')
                    with np.load(ff,allow_pickle=False)as r:
                        np.testing.assert_array_equal(z,r['z'])
                        np.testing.assert_array_equal(v,np.linalg.norm(r['u'],axis=-1).astype('f'))
        marg=True;sr=[]
        for t in (0,1):
            data=np.array(lens[t])
            mu=center(data.mean(1,dtype=float))
            q=np.percentile(data,[10,50,90])
            if label=='MD':
                base[t]=q;norms[t]=mu
                halves=[]
                for ix in time:
                    a,b=(center(data[:,I].mean(1,dtype=float))for I in np.split(ix,2))
                    halves.append(corr(a,b))
                r=np.mean(halves);ceiling[t]=r,math.sqrt(2*r/(1+r))
            rel=q/base[t]
            h,c=ceiling[t];p=corr(mu,norms[t]);sr.append(p/c)
            row=expect[label,t]
            values=list(q)+list(rel)+[p,h,c,p/c]
            np.testing.assert_allclose(values,[float(row[k])for k in ('q10','q50','q90','r10','r50','r90','correlation','split_half','ceiling','relative_corr')],rtol=2e-6,atol=1e-7)
            ok=min(rel)>=.9 and max(rel)<=1.1 and p/c>=.9
            assert ok==(row['adequate']=='True')
            marg=marg and ok
        assert marg==report[label]['marginal']
        power=np.array(spectra).mean(0)
        if label=='MD':target=power
        for j,k in enumerate(n2):
            row=sp[label,k]
            np.testing.assert_allclose(power[j],[float(row['longitudinal']),float(row['transverse'])],rtol=1e-12)
        c=np.where(n2<=(4 if label=='E2'else 16),count,0)
        ratio=(power.T@c).sum()/(target.T@c).sum()
        assert abs(ratio-report[label]['spectrum_ratio'])<1.e-10
        allowed=marg and (label not in ['E2','E4']or .8<=ratio<=1.2)
        assert allowed==report[label]['adequate']
        print(tag,label,'propensity ratios',np.round(sr,6),'power ratio',round(ratio,6),'adequate',allowed,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    for t in sys.argv[1:]:verify(t)
