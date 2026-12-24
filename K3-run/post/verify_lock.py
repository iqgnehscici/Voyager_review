"""Check the protected inputs and held-out receipts with Python's standard library.
Use --analysis to require the original weights and executables too. Use --full to require
all protected files plus each per-structure binary prediction file from K3-fresh-data.
No weights, native binaries or study code are executed.
"""
from pathlib import Path
import csv,datetime,hashlib,json,sys
LOCK_SHA='29b381db3e563bdec570908a1852bef997287a74006e7e2655acf6da23dda95e'
root=Path(__file__).resolve().parents[1]
def sha(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def obj(p):return json.loads(p.read_text(encoding='utf8'))
def readtime(s):
    x=datetime.datetime.fromisoformat(s)
    assert x.tzinfo is not None
    return x
def run(analysis,full):
    lock=root/'locks/confirmatory.json'
    assert sha(lock)==LOCK_SHA
    doc=obj(lock)
    sums=obj(root/'results/heldout.json')
    assert sums['holdout_lock_sha256']==LOCK_SHA
    assert doc['primary']=='HS58' and doc['launches']==24 and doc['draws']==256
    assert doc['one_sided_alpha']==.01
    assert sha(root/'locks/00-Plan.md')==sha(root.parent/'K3-study/K3-research-plan.md')
    assert doc['tools_sha']==sha(root.parent/'K3-study/k3_tools.py')
    validated=missing=0
    seen=set()
    for fields in [doc['manifest'],doc['HS58']['protected'],doc['HS55']['protected']]:
        for name,code in fields.items():
            src=(root/name).resolve()
            assert src.is_relative_to(root) and src not in seen
            seen.add(src)
            if not src.is_file():
                assert not analysis and src.suffix in ('.pt','.dll','.exe'),name
                missing+=1
                continue
            assert sha(src)==code,name
            validated+=1
    assert missing in (0,6)
    print('Local lock',doc['utc'],LOCK_SHA)
    print('Protected inputs checked',validated,'omitted binary inputs',missing)
    for tag in ('HS58','HS55'):
        r=doc[tag]
        assert r['ids']==list(range(80))==r['late_ids'] and not r['formal']
        base=root/'results'/tag/'test'
        receipt=obj(base/'receipt.json')
        assert readtime(receipt['utc'])>readtime(doc['utc'])
        assert receipt['lock_sha']==LOCK_SHA and receipt['tag']==tag
        done=omitted=0
        for name,h in receipt['files'].items():
            p=base/name
            assert p.resolve().parent==base
            if not p.is_file():
                assert not full and name.endswith('.npz')and name.startswith('test-'),p
                omitted+=1
            else:
                assert sha(p)==h,p
                done+=1
        assert done+omitted==168 and omitted in (0,80)
        for idx in r['ids']:
            key=f'test-{idx:04}'
            assert all(key+'.'+suffix in receipt['files']for suffix in ('npz','json'))
            rec=obj(base/(key+'.json'))
            assert (rec['sha'],rec['role'],rec['id'],rec['draws'],rec['lag'])==(r['model_sha'],'test',idx,256,r['lag'])
        dec=obj(base/'decision.json')
        assert all(sums[tag][k]==v for k,v in dec.items())
        assert sums[tag]['eligibility']==r['gates'] and sums[tag]['n']==80
        assert sums[tag]['lag']==r['lag'] and sums[tag]['overlap']==obj(base/'limits.json')['overlap']
        print(tag,'receipt',receipt['utc'],'verified',done,'omitted binary measurements',omitted)
    diff=sums['HS58']['overlap']-sums['HS55']['overlap']
    assert diff==sums['overlap_difference']
    assert sums['matched']==(abs(diff)<=.05 and all(.45<=sums[t]['overlap']<=.55 for t in ('HS58','HS55')))
    assert not sums['full_case']
    print('Internal consistency verified. This is a local record, not third-party time certification.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions.')
    assert set(sys.argv[1:])<={'--analysis','--full'}
    run('--analysis'in sys.argv or '--full'in sys.argv, '--full'in sys.argv)
