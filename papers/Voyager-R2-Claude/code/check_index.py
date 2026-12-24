"""Check reader-facing relative links, entered claim evidence and headline PDFs."""
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import unquote,urlparse
import csv,re,sys
root=Path.cwd()
bad=[]
total=0
def visit(base,target):
    global total
    ref=urlparse(target)
    if ref.scheme or not ref.path:return
    p=(base/unquote(ref.path)).resolve()
    if not p.is_relative_to(root):
        # The local copy refers to its frozen sibling.
        assert 'Voyager-R1' in p.parts,str(p)
        return
    total+=1
    if not p.exists():bad.append(str(p.relative_to(root)))
class Links(HTMLParser):
    def handle_starttag(self,tag,attrs):
        for name,value in attrs:
            if name in ('src','href'):visit(root,value)
for page in ['START.html','Explore.html']:Links().feed((root/page).read_text())
for p in list(root.glob('*.md'))+list((root/'review/stages').glob('*.md'))+[root/'notes/measurement_gate.md',root/'notes/lag_audit.md']:
    for name in re.findall(r'(?<!!)\]\(([^)\n]+)\)',p.read_text()):
        if name.startswith('1-e^'):continue
        visit(p.parent,name)
with open("claims.csv",newline='') as f:
    items=list(csv.DictReader(f))
    assert len(set(r['id'] for r in items))==len(items)
    for r in items:
        assert all(r.values())
        for k in ['stage','evidence']:visit(root,r[k])
for d in ['mixing','mixsm','palsm','palette','paper','sm','ranking','ranksm','guide','intervention','stats','companion','detector','timing']:
    for p in (root/d).glob('*.tex'):
        if p.stem=='Sample' or (d=='sm' and p.stem.startswith('10')):continue
        for v in re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^{}]+)\}',p.read_text()):
            if '#' not in v:visit(p.parent,v if v.endswith('.pdf') else v+'.pdf')
        for v in re.findall(r'\\input\{([^{}]+)\}',p.read_text()):
            if '#' not in v:visit(p.parent,v if v.endswith('.tex') else v+'.tex')
print('Links checked',total,'claim rows',len(items),'unique missing',len(set(bad)))
if bad:
    print('\n'.join(sorted(set(bad))))
    if '--draft' not in sys.argv:raise SystemExit(1)
