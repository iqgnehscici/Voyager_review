"""Check the local R2 scientific record. No model calls, no writes to inputs.
Run from the R2 root. Compact distributions verify only the material included.
The existence of a digest does not independently timestamp the scientific work."""
import datetime as dt
import re,hashlib,json,sys
from pathlib import Path
def digest_file(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for part in iter(lambda:f.read(1<<19),b''):h.update(part)
    return h.hexdigest()
def digest_str(s):return hashlib.sha256(s.encode()).hexdigest()
def verify_local_list(root,path,compact=False):
    checked=0;missing=[]
    for line in Path(path).read_text().splitlines():
        if not line.strip():continue
        h,name=line.split(maxsplit=1)
        p=Path(root)/name
        if compact and not p.is_file():
            missing.append(name);continue
        assert digest_file(p)==h,str(p)
        checked+=1
    return checked,missing
def pretests(compact=False):
    items=Path("protocol/locked.log").read_text().splitlines()
    assert len(items)%2==0
    tally=0;omitted=[]
    for t,row in zip(items[0::2],items[1::2]):
        dt.datetime.fromisoformat(t.replace("Z","+00:00"))
        h,name=row.split(maxsplit=1)
        p=Path(name)
        if compact and not p.exists():omitted.append(name);continue
        assert digest_file(p)==h,p
        if name.startswith("protocol/"):
            note=Path(name+".sha256")
            if note.is_file():assert row==note.read_text().strip()
        tally+=1
    return dict(checked=tally,omitted=omitted)
def signoffs(partial=False,compact=False):
    r=Path("review")
    body=(r/"dialogue.md").read_text()
    name='turns.tsv'
    if compact and (r/'portable.tsv').is_file():
        name='portable.tsv'
        prev=[a.split('\t') for a in (r/'turns.tsv').read_text().splitlines()]
        now=[a.split('\t') for a in (r/name).read_text().splitlines()]
        assert [a[:3] for a in prev]==[a[:3] for a in now]
    rows=[a.split('\t') for a in (r/name).read_text().splitlines()]
    parts=re.split(r'(?m)^----(?:GPT|Gemini Neon)$',body)
    tags=re.findall(r'(?m)^----(?:GPT|Gemini Neon)$',body)
    assert len(tags)==len(rows) and not parts[-1].strip(),(len(tags),len(rows))
    assert len(rows)%2==0 or partial
    status={};warning=0;envelopes=0
    for i,(t,j,who,sig) in enumerate(rows):
        assert who==['GPT','Gemini Neon'][i%2] and int(j)==380+i//2
        assert tags[i]=='----'+who
        p=parts[i]
        if not i%2:
            p=p.split("## R"+j+"\n\n",1)[1]
        text=p.strip()+'\n'+tags[i]
        if digest_str(text)!=sig:
            # Signatures follow variable numbers of blank lines.
            text=p.lstrip()+tags[i]
        assert digest_str(text)==sig,(j,who)
        if not compact:
            source=r/'turns'/(('Neon_'+j+'.md') if i%2 else ('Q'+j+'.txt'))
            assert text==source.read_text().strip(),source
            if i%2:
                replies=[]
                for env in (r/'turns').glob('turn'+j+'*.json'):
                    if not re.fullmatch('turn'+j+r'(_[a-z0-9]+)?\.json',env.name):continue
                    if not env.stat().st_size:continue
                    d=json.loads(env.read_text())
                    if d.get('response','').strip()==text:replies.append(d)
                assert replies,(j,'no original signed body')
                for d in replies[:1]:
                    status[d['status']]=status.get(d['status'],0)+1
                    if d['status']!='SUCCESS':
                        assert d['error'].startswith('Individual quota reached.')
                        assert '\t'+j+'\t' in (r/'transport.tsv').read_text()
                        warning+=1
                    envelopes+=1
    return dict(digest_source=name,signed_rounds=len(rows)//2,pending=len(rows)%2,status=status,
                matched_desktop_replies=envelopes,retained_error_with_body=warning)
def main():
    if not __debug__:raise RuntimeError('Assertions must remain enabled')
    compact='--compact' in sys.argv
    results={'locks':pretests(compact),'discussion':signoffs('--partial' in sys.argv,compact)}
    versions={}
    if not compact:
        for p in sorted(Path("review").glob('**/MANIFEST.sha256')):
            versions[str(p.parent)]=verify_local_list(p.parent,p)[0]
    current={}
    for p in sorted(Path("review").glob('**/MANIFEST.sha256')):
        if p.parent.name.endswith("3"):
            # Current document and figure files live at top level in the release.
            n,missing=verify_local_list('.',p,True)
            assert all(x.startswith('text/') for x in missing)
            current[p.parent.name]=n
    assert set(current)=={'M3','P3','V3','K3'},sorted(current)
    results['circulating_drafts']=current
    n,missing=verify_local_list('.','audit/technical_pair.sha256',compact)
    assert n>=7 and all(x.startswith('build/pages/') for x in missing)
    results['technical_pdfs_and_local_extracts']=n
    results['version_checks']=versions
    shipped=Path("CONTENTS.sha256")
    if shipped.exists():results['bundled']=verify_local_list('.',shipped)[0]
    print(json.dumps(results,indent=2))
if __name__=='__main__':main()

