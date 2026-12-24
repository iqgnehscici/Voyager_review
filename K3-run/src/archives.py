"""Validate public archives and extract numerical inputs only. No scripts from them are run."""
from pathlib import Path
import tarfile,zipfile,io,hashlib,json,re,os,sys,time
import numpy as np
from hard import mic
from prepare import atomic,asjson,now
from pilot import csvout
from scipy.spatial import cKDTree
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()
def post(group):
    path,name=('data/gbmeta.json','GlassBench.zip') if group=='GB' else ('data/hsmeta.json','DATA_PACKAGE.zip')
    a=next(v for v in json.loads(Path(path).read_text(encoding='utf-8'))['files'] if v['key']==name)
    f=Path('data')/name
    assert f.stat().st_size==a['size']
    with f.open('rb') as fp:d=hashlib.file_digest(fp,'md5').hexdigest()
    assert 'md5:'+d==a['checksum']
    print(now(),name,f.stat().st_size,d,flush=True)
    asjson(Path(f'locks/{group}-integrity.json'),dict(name=name,bytes=a['size'],md5=d,utc=now()))
    return zipfile.ZipFile(f)
def fingerprint(x,z,L):
    # A translation and label-order invariant pair-distance fingerprint. Rounded for tolerance.
    y=np.minimum(x%L,np.nextafter(L,0.))
    tree=cKDTree(y,boxsize=L)
    dist,idx=tree.query(y,k=5)
    assert np.all(dist[:,1]>.3)
    hsh=hashlib.sha256()
    for t in np.unique(z):
        hsh.update(np.sort(np.round(dist[z==t,1:],6).ravel()).tobytes())
    return hsh.hexdigest()
def gb_extract(z,t):
    root=Path('data/GB')/t;root.mkdir(exist_ok=True,parents=True)
    base='GlassBench/KA2D_trajectories/'
    (root/'readme.txt').write_bytes(z.read(base+'README'))
    nt=300 if t=='23' else 3000
    targets={5:.1,40:1500000.} if t=='23' else {1:.11,5:1781.79}
    index={};seen=set();headers={};vhash=set();rows=[];tic=time.time()
    with z.open(base+f'T0.{t}.tar.xz') as part, tarfile.open(fileobj=part,mode='r|xz') as tf:
        for member in tf:
            if not member.isfile() or not member.name.endswith('.npz'):continue
            if member.name==f'T0.{t}/.npz':
                with np.load(io.BytesIO(tf.extractfile(member).read()),allow_pickle=False)as extra:
                    assert set(extra.files)=={'x','y'} and extra['x'].ndim==extra['y'].ndim==0
                print('Metadata only',member.name,member.size,'bytes, x and y scalars',flush=True)
                continue
            m=re.search(r'(train|test)/N1290T0\.(\d+)_(\d+)_tc(\d+)\.npz$',member.name)
            if not m or m.group(2)!=t:raise ValueError(member.name)
            side,i,tc=m.group(1),int(m.group(3)),int(m.group(4))
            assert (i,tc) not in seen and 1<=i<=nt
            seen.add((i,tc))
            if tc not in targets:continue
            if member.size>2500000:raise ValueError('bad file size')
            with np.load(io.BytesIO(tf.extractfile(member).read()),allow_pickle=False) as f:
                L=float(np.asarray(f['box']).item())
                x=np.array(f['initial_positions'],float)
                types=np.array(f['types'],np.int32)
                y=np.array(f['positions'],float)
            assert x.shape==(1290,2) and types.shape==(1290,) and y.shape==(20,1290,2)
            assert np.isfinite(x).all() and np.isfinite(y).all() and sorted(np.unique(types))==[1,2,3]
            assert .99*32.8962<L<1.01*32.8962
            sig=digest(x)
            if i in headers:assert headers[i]==(sig,digest(types),L,side)
            else:headers[i]=(sig,digest(types),L,side)
            if i not in index:index[i]=fingerprint(x,types,L)
            u=mic(y-x,L)
            key=[digest(v) for v in u]
            reused=sum(q in vhash for q in key)
            vhash.update(key)
            split='train' if i<=nt*.4 else ('val' if i<=nt*.5 else 'test')
            rows.append(dict(id=i,tc=tc,lag=targets[tc],archive=side,split=split,x=sig,signature=index[i],u=digest(u),duplicate_launches=reused,
                unique_launches=len(set(key)),wrap_count=int(np.sum(np.any(abs(y-x)>L/2,axis=-1))),max_norm=float(np.linalg.norm(u,axis=-1).max())))
            p=root/f'{i:04}_{tc:02}.npz'
            atomic(p,x=x,types=types,box=L,u=u,lag=targets[tc],tc=tc,split=split,origin=side)
            if len(rows)%100==0:print(now(),t,len(rows),'sec',round(time.time()-tic),flush=True)
    rows.sort(key=lambda v:(v['id'],v['tc']))
    csvout(root/'manifest.csv',rows)
    assert len(rows)==nt*2 and len(index)==nt and len(seen)==nt*(8 if t=='23' else 6)
    mismatch=[r['id']for r in rows if (r['split']=='test')!=(r['archive']=='test')]
    print(t,'unique ID, fingerprints',len(index),len(set(index.values())),'mismatch',len(mismatch),'duplicates',sum(r['duplicate_launches']+20-r['unique_launches']for r in rows),flush=True)
    assert not mismatch and len(set(index.values()))==nt
    assert all(r['duplicate_launches']==0 and r['unique_launches']==20 for r in rows)
    # Check repeated standardized initial velocity patterns in the earliest frame.
    sig=[]
    for i in range(1,nt+1):
        with np.load(root/f'{i:04}_{min(targets):02}.npz') as f:
            v=f['u'].reshape(20,-1);v/=np.linalg.norm(v,axis=1)[:,None]
            sig.append(v)
    # Matched launch index cosine across successive starts versus permuted index.
    a=np.array(sig)
    lag=np.einsum('rij,rij->ri',a[1:],a[:-1]);ref=np.einsum('rij,rij->ri',a[1:],np.roll(a[:-1],1,axis=1))
    asjson(root/'audit.json',dict(utc=now(),starts=nt,files=len(seen),matched_mean=lag.mean(),matched_max=lag.max(),other_mean=ref.mean(),other_max=ref.max(),
        role_counts={k:sum(r['split']==k for r in rows)//2 for k in ('train','val','test')}))
def parse_snapshot(stream,n):
    a=stream.readline().split()
    assert int(a[0])==n
    L=np.fromstring(stream.readline().decode(),sep=' ')
    assert len(L)==3 and np.ptp(L)<1.e-9
    data=np.loadtxt(stream,usecols=(1,2,3,4),ndmin=2)
    assert data.shape==(n,4) and np.isfinite(data).all()
    t=(data[:,3]!=.50).astype('i')
    assert np.array_equal(.5-.075*t,data[:,3]) and np.bincount(t).tolist()==[int(.3*n),int(.7*n)]
    return np.ascontiguousarray(data[:,:3]),t,float(L[0])
def hs_extract(z):
    d=Path('data/HSpub');d.mkdir(exist_ok=True)
    base='DATA_PACKAGE/DATA/data_HS_pf_0.58_N_100000/data_propensity/run_1001/'
    names=z.namelist()
    members=set(names)
    starts=[];rows=[];keys=[];x0=None
    ids=[1,10000,100000]
    for f in ids:(d/str(f)).mkdir(exist_ok=True)
    for j in range(1,51):
        root=base+f'Prun{j}_fcom/'
        mapping={float(h.split('.t')[-1].split('.sph')[0]):h for h in names if h.startswith(root+'snapshots/mov.') and h.endswith('.sph')}
        assert len(mapping)==30 and all(t in mapping for t in [0]+ids)
        key=z.read(root+'seed.txt').decode().strip() if root+'seed.txt' in members else None
        if key is not None:keys.append(key)
        with z.open(mapping[0])as stream:x,types,L=parse_snapshot(stream,100000)
        if x0 is None:x0=x;z0=types;L0=L
        assert np.array_equal(z0,types) and L0==L
        diff=float(np.max(abs(mic(x-x0,L))))
        assert diff<1.e-6,diff
        starts.append(digest(x))
        for t in ids:
            with z.open(mapping[t])as stream:y,ty,b=parse_snapshot(stream,100000)
            assert np.array_equal(ty,types) and b==L
            u=y-x
            rows.append(dict(launch=j,time=t,seed=key,start=digest(x),du=digest(u),max_difference=diff,
                length=float(np.linalg.norm(u,axis=1).mean()),com=float(np.linalg.norm(u.mean(0))),wrapped=int((abs(u)>L/2).any(1).sum())))
            np.save(d/str(t)/f'{j:02}.npy',u)
        if j%5==0:print(now(),'hard',j,rows[-2],flush=True)
    assert len(set(r['du']for r in rows))==len(rows)
    csvout(d/'manifest.csv',rows)
    atomic(d/'base.npz',x=x0,types=z0,box=L0)
    asjson(d/'audit.json',dict(utc=now(),box=L0,seeds=len(keys),unique_seeds=len(set(keys)),start_sha_count=len(set(starts)),times=sorted(mapping),n=100000,launches=50))
    print('seeds',len(keys),len(set(keys)),'starting hashes',len(set(starts)),flush=True)
if __name__=='__main__':
    for group in sys.argv[1:]:
        with post(group) as z:
            if group=='GB':
                for t in ['23','30']:gb_extract(z,t)
            elif group=='HS':hs_extract(z)
            else:raise ValueError(group)
