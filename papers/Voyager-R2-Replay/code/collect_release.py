"""Internal release builder. Use from the complete author tree, not a partial reader.
Never includes the underlying position files or a raw agent envelope.
"""
from pathlib import Path
import hashlib,subprocess,json,sys,re,zipfile,os
from collections import Counter

def sha(b):return hashlib.sha256(b).hexdigest()
def textsha(s):return sha(s.encode())
home=str(Path.home()).encode()
def portable(b):
    # The author directory is irrelevant to the scientific text.
    return b.replace(home,b"/LOCAL_USER")
def port_v(s):
    return portable(s.encode()).decode()

def portable_rows():
    log=Path("review/dialogue.md").read_text()
    cols=Path("review/turns.tsv").read_text().splitlines()
    tags=re.findall(r'(?m)^----(?:GPT|Gemini Neon)$',log)
    parts=re.split(r'(?m)^----(?:GPT|Gemini Neon)$',log)
    assert len(tags)==len(cols) and not parts[-1].strip()
    out=[]
    for i,l in enumerate(cols):
        t,n,w,h=l.split('\t')
        s=parts[i]
        if i%2==0:s=s.split('## R'+n+'\n\n',1)[1]
        text=s.strip()+'\n'+tags[i]
        if textsha(text)!=h:text=s.lstrip()+tags[i]
        assert textsha(text)==h
        out.append('\t'.join((t,n,w,textsha(port_v(text)))))
    return ('\n'.join(out)+'\n').encode()

def refpaths(p):
    for x in re.findall(r'\]\(([^)\n]+)\)',p.read_text()):
        if x.startswith(('http://','https://','file:','#','mailto:')):continue
        r=(p.parent/x.split('#')[0]).resolve()
        if r.is_relative_to(Path.cwd()) and r.is_file():yield r.relative_to(Path.cwd())

def fixed_files(full,trial):
    out=set()
    for pat in ['*.tex','*.pdf']:
        for doc in 'mixing mixsm palette palsm paper sm ranking ranksm stats timing companion intervention guide detector'.split():
            out.update(p for p in Path(doc).glob(pat) if p.stem!='Sample')
    out.update(Path('figures').glob('*.pdf'))
    for pat in ['protocol/*','audit/*','review/stages/*.md','review/*.md','review/*.tsv','review/*/MANIFEST.sha256','review/*/*/MANIFEST.sha256',
                'review/manuscripts/*','review/mixing/*','review/palette/*','review/ranking/*','notes/*.md',
                'checks/**/*.json','checks/**/*.sha256','checks/**/*.md','checks/**/*.py','checks/**/*.log',
                'START.html','Explore.html','code/document_compare.py','code/reading_copy.py','figures/readout.png','figures/rank_result.png','figures/rank_duo.png','code/rebuild_docs.py','code/check_index.py','data/README.md','literature/14799045.json','code/verify_round.py','requirements.txt','audit/*.log']:
        out.update(p for p in Path('.').glob(pat) if p.is_file())
    for p in sorted(Path('review/stages').glob('*.md')):
        out.update(refpaths(p))
    for n in ['FOR_CLAUDE.md','README.md','中文重要结论.md','REPRODUCE.md','claims.csv','REVIEW_PROMPT.md']:
        p=Path(n)
        if p.is_file():
            out.add(p)
            if p.suffix=='.md':
                out.update(q for q in refpaths(p) if q.suffix not in ['.npz','.png'])
        elif not trial:raise FileNotFoundError(n)
    import csv
    if Path('claims.csv').is_file():
        with Path('claims.csv').open() as f:
            for row in csv.DictReader(f):
                out.add(Path(row['stage']))
                out.add(Path(row['evidence']))
    for ln in Path('protocol/locked.log').read_text().splitlines()[1::2]:out.add(Path(ln.split(maxsplit=1)[1]))
    if full:
        for pat in ['results/**/*','code/*.py','code/*.cpp','code/explore_template.html','checks/**/*','notes/*','figures/*.png',
                    'review/turns/Neon_*.md','literature/KA*.json','literature/14799045.json','audit/*']:
            out.update(p for p in Path('.').glob(pat) if p.is_file() and '__pycache__' not in p.parts)
        out.update(map(Path,['reproduce.py','data/rest2.npz']))
    return sorted(p for p in out if p.is_file() and not p.name.startswith('.') and p.suffix not in {'.pyc','.part'})

def pack(full,trial):
    paths=fixed_files(full,trial)
    data={"review/portable.tsv":portable_rows()}
    changed=[]
    for p in paths:
        assert not p.is_symlink() and p.resolve().is_relative_to(Path.cwd())
        assert not (p.parts[0]=='data' and str(p) not in {'data/rest2.npz','data/README.md'})
        assert not (p.parts[0]=='build' or p.name.startswith('turn') and p.suffix=='.json')
        b=p.read_bytes()
        if p.suffix in {'.md','.tsv','.txt','.log','.out','.json'}:b2=portable(b)
        else:b2=b
        assert (b"/U"+b"sers/") not in b2,p
        assert not re.search(rb'sk-(?:ant-)?[a-zA-Z0-9_-]{24,}',b2),p
        if b!=b2:changed.append((str(p),sha(b),sha(b2)))
        data[str(p)]=b2
    data['review/portable_paths.tsv']=('name\toriginal_sha256\tportable_sha256\n'+
                                 ''.join('\t'.join(row)+'\n' for row in changed)).encode()
    data['EDITION.txt']=(
        ('Full offline numerical replay. See REPRODUCE.md.\n' if full else
         'Reading edition. Selected results only. Use the separate replay package for computation.\n')+
        'Original coordination files stay in the local author tree. Home directory strings in portable notes are replaced with /LOCAL_USER. The file review/portable_paths.tsv records both hashes. review/turns.tsv contains the original hashes and review/portable.tsv covers the path-masked transcript. Version manifests for superseded drafts are historical records. Final PDF and TeX bytes are unchanged.\n'
        'No raw simulation archives, coordinate files, or agent transport envelopes are distributed. Technical sign-offs are opinions about specific versions, not external replication. ZIP entry times are normalized. Internal dates and hashes are not an external timestamping service.\n'
        'Check this bundle with python3 code/verify_round.py --compact from its top-level directory.\n').encode()
    data['CONTENTS.sha256']=''.join(sha(b)+'  '+key+'\n' for key,b in sorted(data.items())).encode()
    folder='Voyager-R2-'+('Replay' if full else 'Claude')
    dest=Path('build' if trial else 'release')/(folder+'.zip')
    if not full:
        entries=len(data)+len({p for key in data for p in Path(key).parents})
        print('Entry count including directories',entries)
        if not trial:assert entries<1000 and sum(map(len,data.values()))<20_000_000
    with zipfile.ZipFile(dest,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for key,b in sorted(data.items()):
            info=zipfile.ZipInfo(folder+'/'+key,(2026,12,20,12,0,0))
            info.external_attr=0o100644<<16
            z.writestr(info,b,compress_type=zipfile.ZIP_DEFLATED,compresslevel=6)
    with zipfile.ZipFile(dest) as z:
        assert z.testzip() is None
        for key,b in data.items():assert z.read(folder+'/'+key)==b
    print(dest,len(data),'files',sum(map(len,data.values())),'bytes',dest.stat().st_size,'compressed',sha(dest.read_bytes()))
    print(Counter(k.split('/')[0] for k in data))
    print(Counter({k:sum(len(b) for p,b in data.items() if p.split('/')[0]==k) for k in set(p.split('/')[0] for p in data)}).most_common(8))
    return dest

if __name__=='__main__':
    trial='--trial' in sys.argv
    subprocess.run([sys.executable,'code/verify_round.py']+(['--partial'] if trial else []),check=True)
    if not trial:assert Path('ranking/Rank.pdf').is_file() and Path('review/rank_versions/K3/MANIFEST.sha256').is_file()
    files=[pack(full,trial) for full in (False,True)]
    if not trial:
        for info in json.loads(Path('audit/reader.json').read_text()):
            for r in info['sources']:
                assert sha(Path(r['path']).read_bytes())==r['sha256']
            pdf=Path('release')/info['file']
            assert sha(pdf.read_bytes())==info['sha256']
            files.append(pdf)
        assert len(files)==4
        Path('release/SHA256SUMS.txt').write_text(''.join(sha(p.read_bytes())+'  '+p.name+'\n' for p in files))
