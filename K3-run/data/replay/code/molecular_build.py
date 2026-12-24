"""Build the five optional molecular libraries in build/. Purely local.
Use in a separate replay directory. Checks exact binaries against the local record
when the compiler, platform and SDK are the reference versions. No network use.
"""
import subprocess,hashlib,sys,os,json
from pathlib import Path
from tempfile import TemporaryDirectory
ROOT=Path(__file__).resolve().parents[1]
SOURCES={'ka_verlet':'ka','ka_local':'local','ka_quench':'quench','ka_shells':'shells','local_energy':'diff'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    os.chdir(ROOT)
    Path('build').mkdir(exist_ok=True)
    record=Path('audit/libraries.json')
    ref=json.loads(record.read_text()) if record.exists() else None
    compiler=os.environ.get('CXX','c++')
    mac=sys.platform=='darwin'
    version=subprocess.check_output([compiler,'--version'],text=True).splitlines()[:2]
    results=dict(compiler=version,libraries={})
    for key,out in SOURCES.items():
        target='build/lib'+out+('.dylib' if mac else '.so')
        args=[compiler,'-std=c++17','-O3']
        if key=='ka_local':args+=['-ffp-contract=off']
        args+=['-dynamiclib'] if mac else ['-fPIC','-shared']
        args+=['code/'+key+'.cpp','-o',target]
        with TemporaryDirectory(dir='build') as tmp:
            wd=Path(tmp)
            (wd/'build').mkdir()
            (wd/'code').symlink_to(ROOT/'code',target_is_directory=True)
            subprocess.run(args,cwd=wd,check=True)
            h=sha(wd/target)
            if Path(target).exists():
                if sha(Path(target))!=h:raise ValueError('Different existing library. Use a fresh directory. '+target)
            else:(wd/target).rename(target)
        results['libraries'][key]=dict(command=args,sha256=h)
        same=bool(ref and h==ref['libraries'][key]['sha256'])
        print(target,h, 'original bytes' if same else ('other platform or settings' if ref else 'first audit'))
        if '--exact' in sys.argv:assert same,key
    if '--record' in sys.argv:
        with record.open('x') as f:json.dump(results,f,indent=2);f.write('\n')
if __name__=='__main__':main()
