"""Optional data-lineage check when the investigator also has the local caches.

This uses the retained simulation outputs and G1 hit arrays. It recomputes
the reductions in a temporary directory, WITHOUT integrating the trajectories
a second time or contacting a data provider. Source setup in REPRODUCE.md
is needed first on a machine that does not have the author caches.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib,json,os,subprocess as sp,sys,shutil,time

root=Path(__file__).resolve().parents[1]
modules={
    'base':['molecular_build --exact'],
    'early':['glass_analyze 1_044 1_04685 1_050 1_056 2_050 2_056 2_04685 3_050 4_050',
             'colors test','colors 2','colors 4','conditional_correlation test',
             'conditional_correlation 2','conditional_correlation 4','glass_summary --seal',
             'record_cards --export','pooled_integer','score_replay'],
    'later':['orbit_export','temper_export','rank_export','step_export'],
    'archive':['public_ranks pilot','public_export pilot','public_ranks reserved',
               'public_export reserved','public_independent reserved','address_roster retrieve',
               'duo_names','duo_fetch','duo_provenance','duo_export_big','duo_fields','duo_info'],
}
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def run(modes):
    if not __debug__:raise RuntimeError('Run with normal Python assertions.')
    active=['base']+modes
    if set(modes)-{'early','later','archive'}:raise ValueError('Choose early, later or archive')
    expected={'early':['hits','starts','quench','G2','G4'],'later':['thermal','ranks','step','orbits','starts'],
              'archive':['starts','public_ranks','duo']}
    folders={q for m in modes for q in expected[m]}
    for f in sorted(folders):
        if not (root/'data'/f).is_dir():raise SystemExit("Cache absent. Read REPRODUCE.md first: "+f)
    target=root/'build'
    target.mkdir(exist_ok=True)
    env=dict(os.environ)
    for k in 'OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS VECLIB_MAXIMUM_THREADS NUMEXPR_NUM_THREADS'.split():
        env[k]='1'
    env.update(PYTHONHASHSEED='0',PYTHONDONTWRITEBYTECODE='1')
    report={'scope':'Cached reductions only. No new simulation or network fetch. A program that validates existing arrays may leave their modification times unchanged. Only rewritten files are counted below.','tasks':[]}
    with TemporaryDirectory(prefix='reductions-',dir=target) as d:
        dest=Path(d)
        for f in ['results','checks','audit','protocol','code','literature']+['data/'+a for a in sorted(folders)]:
            shutil.copytree(root/f,dest/f,ignore=shutil.ignore_patterns('__pycache__','*.part','*.pyc'))
        (dest/'logs').mkdir()
        if 'archive' in modes:
            for cohort in ('pilot','reserved','address','duo'):
                rows=json.loads((dest/'checks'/(cohort+'_receipt.json')).read_text())
                for row in rows:
                    p=dest/'data'/('duo' if cohort=='duo' else 'public_ranks')/('T%s_%d.npz'%(row['T'],row['id']))
                    assert p.is_file(),p.name
        def inventory():
            return {p.relative_to(dest):p.stat().st_mtime_ns for f in ('results','audit','checks')
                for p in (dest/f).rglob('*') if p.is_file()}
        old=inventory()
        for mod in active:
            for line in modules[mod]:
                name,*args=line.split()
                print(mod,line,flush=True)
                t=time.monotonic()
                p=sp.run([sys.executable,'-u','code/'+name+'.py',*args],cwd=dest,env=env,
                         stdout=sp.PIPE,stderr=sp.STDOUT,text=True)
                if p.returncode:
                    print(p.stdout[-1700:],flush=True)
                    raise SystemExit(p.returncode)
                report['tasks'].append({'task':line,'seconds':round(time.monotonic()-t,3)})
        files={'same':[],'json_key_order':[],'different':[],'extra':[]}
        for f,ts in sorted(inventory().items()):
            if ts==old.get(f):continue
            key='extra' if not (root/f).is_file() else 'same' if digest(dest/f)==digest(root/f) else 'different'
            if key=='different' and f.parent==Path('checks') and f.name.endswith('_receipt.json'):
                a,b=[json.dumps(json.loads(p.read_text()),sort_keys=True,allow_nan=False).encode() for p in (root/f,dest/f)]
                if a==b:
                    key='json_key_order'
                    report.setdefault('receipt_checks',{})[str(f)]=dict(original=digest(root/f),cached=digest(dest/f),canonical_sha256=hashlib.sha256(a).hexdigest())
            files[key].append(str(f))
        report['comparison']=files
        with open(target/('cache_'+'_'.join(modes)+'.json'),'w') as handle:
            json.dump(report,handle,indent=2);handle.write('\n')
        print('Rewritten',len(files['same']),'sorted JSON accessions',files['json_key_order'],'different',files['different'],'extra',files['extra'])
        if files['different'] or files['extra']:raise SystemExit(3)
if __name__=='__main__':run(sys.argv[1:] or ['early','later','archive'])

