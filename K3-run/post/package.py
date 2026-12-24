"""Build local study packages from files under K3-run, with explicit inclusions.
Use python post/package.py build or check, or plan to print the sizes. No publication or upload.
"""
from pathlib import Path
import datetime,hashlib,json,os,sys,zipfile
root=Path('deliverables')
out=Path('results')
TAGS=('HS58','HS55')
types=('review','vectors','analysis','fresh-data')
def sha(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def files(d):
    for top,dirs,items in os.walk(d):
        dirs[:]=sorted(n for n in dirs if n not in ('__pycache__','within-pairdata','smoke','smoke-centered'))
        for k in sorted(items):
            yield Path(top)/k
def bundle(kind):
    assert kind in types
    entries={}
    def add(p,target=None):
        p=Path(p);name='K3-run/'+p.as_posix() if target is None else target
        assert not name.startswith('/') and '..' not in Path(name).parts
        assert name not in entries or entries[name]==p
        entries[name]=p
    def tree(d):
        for p in files(d):add(p)
    if kind=='fresh-data':
        for path in ['data/HS','data/age','data/confined']:tree(path)
        for tag in TAGS:
            for d in ['test','val','val512']:
                for p in (out/tag/d).glob('*.npz'):add(p)
        add('DATA.md')
        return entries
    for p in Path('.').glob('*.md'):add(p)
    for p in ('K3-results.pdf','requirements.txt','results/heldout.json','results/proof-tests.json'):add(p)
    for p in ('Block-velocities','Rank-sharpness'):
        add(p+'.pdf')
        add('post/'+p+'.tex')
    for s in ('block_bound','sharpness'):add('post/'+s+'.py')
    for s in ('block-velocities','sharpness'):tree(out/s)
    for p in ['figures','results/measurement','results/archive','results/age','results/integrity','locks']:tree(p)
    # The small review kit contains the source in the local study lock, without native executables.
    for p in Path('src').iterdir():
        if p.suffix in ('.py','.c','.cpp','.h'):add(p)
    for p in Path('post').glob('*.py'):add(p)
    for p in ['logs/quartet.txt','logs/horizon-check.txt','results/HSpub/10000/pairing-filter/summary.csv','results/kernel-timing.json']:add(p)
    for n in ['check_provenance.py','k3_tools.py','training_geometry_T0.30.npz','design_check.txt','dry_run.txt','hard_spheres.txt','provenance.txt','k3_design_check.py','K3-research-plan.md']:
        add('../K3-study/'+n,'K3-study/'+n)
        if n in ('k3_tools.py','check_provenance.py'):add('../K3-study/'+n,'K3-run/src/'+n)
    tree(out/'sensitivity')
    tree(out/'assignment')
    tree(out/'contact')
    tree(out/'endpoint-bound')
    add('post/Diagnostic-design.md')
    add('post/Contact-design.md')
    for tag in TAGS:
        for sub in ['val','test']:
            for p in (out/'review'/(tag+'-'+sub)).glob('*'):
                if p.is_file():add(p)
        for d in ['design','quartets/test','quality','numerics']:tree(out/tag/d)
        for p in (out/tag/'val').glob('*'):
            if p.suffix in ('.csv','.json')and not p.stem.rsplit('-',1)[-1].isdigit():add(p)
        add(out/tag/'draw-count.csv')
        for p in (out/tag/'test').rglob('*'):
            if p.is_file() and (p.suffix in ('.csv','.svg','.pdf','.png')or
                 (p.suffix=='.json' and (p.name.startswith('test-') or not p.stem.rsplit('-',1)[-1].isdigit()))):add(p)
        for name in ['fit.json','choice.json','candidate-scores.csv','dependence.json']:
            add(Path('models')/tag/name)
    tree(out/'HS4700')
    if kind=='review':return entries
    for tag in TAGS:
        tree(out/'review'/(tag+'-test')/'all')
        tree(out/'review'/(tag+'-contact'))
    tree(out/'review/HS4700')
    if kind=='vectors':return entries
    for p in ['src','models','locks','data/hs-source','results/review']:tree(p)
    for folder in ['data/GB/23','data/GB/30','data/HSpub','data/G6','data/G8','data/G10']:
        for pattern in ('*.csv','*.json'):
            for p in Path(folder).glob(pattern):add(p)
    for p in Path('logs').glob('*.txt'):add(p)
    for p in ('hs.dll','cages.dll','order.dll','grow.exe','grow4700.exe','grow4700.c'):
        add(Path('env')/p)
    for p in ['data/hsmeta.json','data/gbmeta.json','data/ccmeta.json','data/bapst-readme.md']:add(p)
    for p in files(out):
        # Include summaries and ML logs. Omit individual public-benchmark NPZ arrays.
        if p.parts[1] in ('GB','GB23','GB30'):
            if p.suffix=='.npz' or (p.suffix=='.json'and p.stem.rsplit('-',1)[-1].isdigit()):continue
        if p.parts[1] in TAGS and len(p.parts)==4 and p.parts[2] in ('test','val','val512') and p.suffix=='.npz':continue
        add(p)
    return entries
def stamp(name):
    return 'K3-run/'+name+'-SHA256.txt'
def path(kind):
    return root/('K3-'+kind+'.zip')
def make(kind):
    source=bundle(kind)
    meta={}
    target=path(kind)
    temporary=target.with_suffix('.partial')
    with zipfile.ZipFile(temporary,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=2,allowZip64=True)as z:
        for i,(n,f)in enumerate(sorted(source.items())):
            assert f.is_file() and not f.is_symlink(),f
            data=f.read_bytes()
            meta[n]=hashlib.sha256(data).hexdigest()
            z.writestr(n,data)
            if i and i%5000==0:print(kind,i,'of',len(source),flush=True)
        z.writestr(stamp(kind),''.join(f'{digest}  {n}\n'for n,digest in meta.items()))
    temporary.replace(target)
    print('Created',target,len(meta),'members',target.stat().st_size,'bytes',flush=True)
def verify(kind):
    p=path(kind)
    expected=bundle(kind)
    with zipfile.ZipFile(p)as z:
        assert z.testzip() is None
        assert len(set(z.namelist()))==len(expected)+1==len(z.namelist())
        checks={line[66:]:line[:64]for line in z.read(stamp(kind)).decode().splitlines()}
        assert set(expected)==set(checks)
        for name,f in expected.items():
            assert checks[name]==sha(f)==hashlib.sha256(z.read(name)).hexdigest(),name
    s=sha(p)
    print('Verified',p,s,'files',len(expected),'bytes',p.stat().st_size,flush=True)
    return s
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions.')
    what=sys.argv[1]
    jobs=sys.argv[2:]or list(types)
    if what=='plan':
        for kind in jobs:
            src=bundle(kind)
            print(kind,len(src),sum(f.stat().st_size for f in src.values()if f.is_file()),[n for n,p in src.items()if not p.exists()])
    elif what in ['build','check']:
        root.mkdir(exist_ok=True)
        if what=='build':
            for kind in jobs:make(kind)
        lines=[]
        for kind in jobs:
            digest=verify(kind)
            lines.append(f'{digest}  {path(kind).name}\n')
        if set(jobs)==set(types):
            (root/'SHA256SUMS.txt').write_text(''.join(lines),encoding='utf-8')
    else:raise ValueError(what)
