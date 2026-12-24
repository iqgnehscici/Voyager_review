"""Recompile all supplied final texts in a disposable directory inside build/.
Optional --visual uses pypdfium2 to compare text and RGB images at 90 dpi.
Run from the project root or a fresh reading/replay copy. Never overwrites PDFs.
"""
from pathlib import Path
import subprocess as sp,tempfile,shutil,json,sys,os,hashlib,importlib.metadata as meta
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def view(p):
    import pypdfium2 as pdf
    h=hashlib.sha256();r=hashlib.sha256()
    doc=pdf.PdfDocument(p)
    for i in range(len(doc)):
        page=doc[i]
        text=page.get_textpage();body=text.get_text_bounded()
        h.update(body.encode());h.update(b'\0')
        text.close()
        bitmap=page.render(scale=1.25)
        r.update(bytes(bitmap.buffer))
        bitmap.close();page.close()
    n=len(doc);doc.close()
    return dict(pages=n,text=h.hexdigest(),render=r.hexdigest())
def main():
    visual='--visual' in sys.argv
    names={x for x in sys.argv[1:] if not x.startswith('--')}
    Path('build').mkdir(exist_ok=True)
    temp=Path(tempfile.mkdtemp(prefix='texts-',dir='build'))
    print(temp,flush=True)
    env=os.environ.copy()
    env.update(SOURCE_DATE_EPOCH='1797710400',TZ='UTC',FORCE_SOURCE_DATE='1')
    out={'edition':'R2','files':{}}
    if visual:out['renderer']='pypdfium2 '+meta.version('pypdfium2')
    dirs='mixing mixsm paper sm palette palsm ranking ranksm guide companion detector intervention timing stats'.split()
    for folder in dirs+['figures']:
        (temp/folder).mkdir()
        for p in sorted(Path(folder).glob('*.pdf' if folder=='figures' else '*.tex')):
            shutil.copy2(p,temp/p)
    for folder in dirs:
        for p in sorted(Path(folder).glob('*.pdf')):
            if p.stem=='Sample' or (names and p.stem not in names):continue
            compiler='xelatex' if folder=='guide' else 'pdflatex'
            tex=p.with_suffix('.tex')
            for j in range(3):
                with (temp/(p.stem+'-run.txt')).open('w') as f:
                    sp.run([compiler,'-no-shell-escape','-interaction=nonstopmode','-halt-on-error',tex.name],
                      cwd=temp/folder,env=env,stdout=f,stderr=sp.STDOUT,check=True)
            log=(temp/p.with_suffix('.log')).read_text(errors='replace')
            problems=[line for line in log.splitlines() if any(x in line for x in
                 ('Overfull','undefined references','undefined citations','multiply defined','Missing character:'))]
            stats=dict(sha256=sha(p),compiler=compiler,byte_equal=sha(p)==sha(temp/p),warnings=problems)
            if visual:
                v1,v2=view(p),view(temp/p)
                stats.update(v1)
                stats['visual_and_text_equal']=v1==v2
                if v1!=v2:stats['other']=v2
            out['files'][str(p)]=stats
            print(p,stats.get('pages'),stats['byte_equal'],stats.get('visual_and_text_equal'),problems[:2],flush=True)
            (temp/'report.json').write_text(json.dumps(out,indent=2)+'\n')
    assert out['files']
    assert not names or set(Path(x).stem for x in out['files'])==names
    assert all((not visual or i['visual_and_text_equal']) and not i['warnings'] for i in out['files'].values())
if __name__=='__main__':main()
