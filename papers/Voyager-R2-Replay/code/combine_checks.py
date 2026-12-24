"""Provenance, not another simulator. Use --verify on the Replay bundle.

Author only: two paths are the extracted roots of the trial editions,
each containing a single offline replay. The long run preceded G10.
Use a second, self-contained run for G8 (revised figure labels) and G10.
The outputs must agree with the actual final files, not just each other.
"""
from pathlib import Path
from collections import Counter, defaultdict
import sys, json, csv, hashlib, ast

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'audit'
REPLAY=OUT/'replay_inventory.tsv'
SUMMARY=OUT/'replay_cover.json'
ADMIN=set(('verify_round check_index collect_release rebuild_docs document_compare '
           'reading_copy history_check reduce_cached combine_checks make_explorer').split())

def sha(f):
    h=hashlib.sha256()
    with f.open('rb') as z:
        for b in iter(lambda:z.read(1048576),b''):h.update(b)
    return h.hexdigest()

def plans(p):
    node=ast.parse(p.read_text())
    value=next(n.value for n in node.body if isinstance(n,ast.Assign) and n.targets[0].id=='PLANS')
    return ast.literal_eval(value)
def tasks(plan):
    names=[]
    for mode,steps in plan.items():
        for s in steps:
            if s==mode+'_score' and mode in {'photo','cubic','trimer','palette','rare','stress'}:
                names.append(mode+'/simulate')
            names.append(mode+'/'+s)
    return names
def allfiles(base):
    for d in ('results','figures'):
        for p in sorted((base/d).rglob('*')):
            if p.is_file() and not p.name.startswith('.'):
                yield p.relative_to(base).as_posix()

def verify():
    summary=json.loads(SUMMARY.read_text())
    assert summary['plan_sha256']==sha(ROOT/'reproduce.py')
    assert sha(REPLAY)==summary['inventory_sha256']
    plan=plans(ROOT/'reproduce.py')
    assert summary['modules']==len(plan)
    origins=defaultdict(set)
    route={}
    for label,receipt in (('baseline','replay_pre_duo.json'),('G8_G10','replay_G8_G10.json')):
        part=summary['phases'][label]
        report=OUT/receipt
        assert sha(report)==part['report_sha256'],receipt
        raw=json.loads(report.read_text())
        focus=('public','duo')
        spec=({m:plan[m] for m in focus} if label=='G8_G10' else
              {m:v for m,v in plan.items() if m!='duo'})
        assert len(raw['tasks'])==part['steps']
        assert [x['task'] for x in raw['tasks']]==tasks(spec)
        assert len(raw['inputs'])==part['staged_inputs']
        assert {k:len(v) for k,v in raw['comparison'].items()}==part['comparison']
        assert not raw['comparison']['different'] and not raw['comparison']['new']
        for entry in raw['tasks']:
            name=entry['task']
            if label=='baseline' and name.split('/')[0] in focus:continue
            assert name not in route
            route[name]=label
        for key in raw['comparison']['identical']:
            if key not in part['superseded']:origins[key].add(label)
    assert route==summary['steps']
    assert set(summary['phases']['baseline']['superseded'])=={
        'figures/rank_external.pdf','figures/rank_external.png'}
    assert not summary['phases']['G8_G10']['superseded']
    assert all(origins[k]=={'G8_G10'} for k in summary['phases']['baseline']['superseded'])
    count=Counter()
    refs=set()
    fig=Counter()
    observed=set()
    with REPLAY.open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            key=row['path']
            rel=Path(key)
            assert not rel.is_absolute() and '..' not in rel.parts
            assert key not in refs and sha(ROOT/key)==row['sha256'],key
            refs.add(key)
            count[row['disposition']]+=1
            if key.startswith('figures/'):fig[row['disposition']]+=1
            phase_credits=set(row['credited_checks'].split(','))&set(summary['phases'])
            assert phase_credits==origins.get(key,set()),key
            assert bool(phase_credits)==(row['disposition']=='replayed'),key
            if phase_credits:observed.add(key)
    assert observed==set(origins)
    assert fig==summary['figures']
    assert count==summary['inventory_counts']
    assert set(allfiles(ROOT))<=refs
    assert set(tasks(plans(ROOT/'reproduce.py')))==set(summary['steps'])
    assert not summary['unresolved']
    print('Checked replay inventory',len(refs),'files including inputs and unreplayed records.',len(summary['steps']),'calculation steps.')
def run(a,b):
    phases=[('baseline',a),('G8_G10',b)]
    focus={'public','duo'}
    expected=plans(ROOT/'reproduce.py')
    initial=plans(a/'reproduce.py')
    # Require the old driver to be exactly the current one minus the two G10 additions.
    assert initial=={k:v for k,v in expected.items() if k!='duo'}
    added1='    "duo":["duo_info","duo_score","duo_audit","duo_plot"],\n'
    added2=('        if m == "duo":\n'
            '            for key in ("tables.npz",):stage("results/duo/"+key)\n'
            '            stage("results/duo_dev/start.csv")\n'
            '            stage("checks/G10_names.json")\n')
    assert (a/'reproduce.py').read_text()==(ROOT/'reproduce.py').read_text().replace(added1,'').replace(added2,'')
    assert sha(b/'reproduce.py')==sha(ROOT/'reproduce.py')
    credit=defaultdict(list)
    staged=defaultdict(list)
    evidence={}
    summary={'plan_sha256':sha(ROOT/'reproduce.py'),'phases':{},'unresolved':[]}
    def add_credits(path,why):
        if why not in credit[path]:credit[path].append(why)
    exclusions={'figures/rank_external.pdf','figures/rank_external.png'}
    for label,d in phases:
        folders=list((d/'build').glob('offline-*'))
        assert len(folders)==1
        run=folders[0]
        report=json.loads((run/'report.json').read_text())
        spec=initial if label=='baseline' else {m:expected[m] for m in ('public','duo')}
        assert [x['task'] for x in report['tasks']]==tasks(spec)
        changed=[]
        for f in sorted((ROOT/'code').glob('*')):
            if f.suffix not in ('.cpp','.py') or f.stem in ADMIN:continue
            key=f.relative_to(ROOT)
            if label=='baseline' and f.stem.startswith('duo_'):continue
            seen=run/key
            assert sha(seen)==sha(d/key)
            if sha(seen)!=sha(f):changed.append(str(key))
        assert changed==(['code/public_plot.py'] if label=='baseline' else [])
        # Validate every input against the published reference, even if regenerated later.
        inputs=set(report['inputs'])
        for name in inputs:
            assert sha(ROOT/name)==sha(d/name),name
            staged[name].append(label)
            if sha(ROOT/name)!=sha(run/name):
                summary['unresolved'].append(label+' dynamic input '+name)
        comp=report['comparison']
        outfiles={k for field in ('identical','different','new') for k in comp[field]}
        assert not outfiles&inputs
        actual={str(p.relative_to(run)) for s in ('results','checks','figures') for p in (run/s).rglob('*') if p.is_file()}-inputs
        assert outfiles==actual
        superseded=[]
        for path in sorted(outfiles):
            reference=ROOT/path
            value=sha(run/path)
            if path in comp['identical']:assert sha(d/path)==value
            if label=='baseline' and path in exclusions:
                superseded.append(path)
                continue
            if not reference.exists() or sha(reference)!=value:
                summary['unresolved'].append(label+' generated '+path)
            else:add_credits(path,label)
        for task in report['tasks']:
            name=task['task']
            if label=='baseline' and name.partition('/')[0] in focus:continue
            assert name not in evidence
            evidence[name]=label
        info=dict(driver=sha(d/'reproduce.py'),report_sha256=sha(run/'report.json'),
                  changed_calculation_code=changed,comparison={k:len(v) for k,v in comp.items()},
                  staged_inputs=len(inputs),steps=len(report['tasks']),superseded=superseded)
        summary['phases'][label]=info
    assert set(tasks(expected))==set(evidence)
    assert all('G8_G10' in credit[k] for k in exclusions)
    summary['steps']=dict(sorted(evidence.items()))
    summary['modules']=len(expected)
    assert len(tasks(expected))==len(evidence)
    phaseset=set(credit)
    for label in ('cache_early','cache_later_archive'):
        r=json.loads((OUT/(label+'.json')).read_text())
        data=r['comparison']
        assert not data['different']+data['extra']
        for path in data['same']:add_credits(path,label)
        for path in data['json_key_order']:
            assert sha(ROOT/path)==r['receipt_checks'][path]['original']
            add_credits(path,label+' (canonical JSON)')
    rows=[]
    for key in sorted(set(allfiles(ROOT))|set(credit)|set(staged)):
        if key in phaseset:role='replayed'
        elif key in credit:role='cache-only'
        elif key in staged:role='input'
        else:role='preserved'
        rows.append((key,sha(ROOT/key),role,','.join(credit.get(key,[])),','.join(staged.get(key,[]))))
    out=ROOT/'build'
    out.mkdir(exist_ok=True)
    with (out/REPLAY.name).open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['path','sha256','disposition','credited_checks','staged_by'])
        w.writerows(rows)
    summary['inventory_counts']=Counter(row[2] for row in rows)
    summary['figures']=Counter(row[2] for row in rows if row[0].startswith('figures/'))
    summary['inventory_sha256']=sha(out/REPLAY.name)
    summary['scope']=('All modules covered by pooled offline replay with G8 rerun and G10 added. '
                      'The two superseded G8 plot files from the first replay are not counted. '
                      'Cache checks start at existing simulation data and archive reductions. '
                      'Input-only and preserved development records do not count as reproduced.')
    (out/SUMMARY.name).write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k!='steps'},indent=2))
    if summary['unresolved']:raise SystemExit(3)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if sys.argv[1:]==['--verify']:verify()
    elif len(sys.argv)==3:run(*(Path(s).resolve() for s in sys.argv[1:]))
    else:raise SystemExit('Use --verify, or two already tested edition roots for author assembly.')

