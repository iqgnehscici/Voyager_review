"""Final G9 readout validation. No sampling based on any movement measurement."""
from public_ranks import previous,entry,np,json,hashlib,Path,one,sha,root,ThreadPoolExecutor
import sys
def newnames():
    used={(m['T'],m['ID']) for m in previous()}
    used.update((m['T'],m['id']) for m in json.loads(Path('checks/G8_names.json').read_text()))
    new=[]
    for t in ('044','056'):
        rng=np.random.Generator(np.random.PCG64([621511,int(t)]))
        for j in range(24):
            pool=[k for k in range(10001+10*j,10011+10*j) if (t,k) not in used]
            assert len(pool)==8
            k=pool[int(rng.integers(8))]
            new.append(dict(T=t,id=k,item=entry(t,k)))
    return new
def getnames():
    p=Path("checks/G9_names.json")
    name=(json.dumps(newnames(),sort_keys=True,indent=2)+'\n').encode('utf-8')
    if p.exists():assert name==p.read_bytes()
    else:p.write_bytes(name)
    digest=hashlib.sha256(name).hexdigest()
    print(len(json.loads(name)),len(name),digest,flush=True)
    return digest,json.loads(name)
def read():
    digest,roster=getnames()
    p=Path("protocol/51_transfer.md")
    assert digest in p.read_text() and hashlib.sha256(p.read_bytes()).hexdigest()==Path(str(p)+'.sha256').read_text().split()[0]
    for s in Path("audit/address_pre.sha256").read_text().splitlines():
        key,path=s.split(maxsplit=1);assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==key
    root.mkdir(parents=True,exist_ok=True)
    h=[(r["T"],r['id']) for r in roster]
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows=[]
        for j,r in enumerate(pool.map(lambda s:one(*s),h),1):
            print(j,r['name'],r['hash'][:12],flush=True);rows.append(r)
    seen=json.loads(Path("checks/reserved_receipt.json").read_text())
    keys={s['sha256'] for s in previous()}|{x['hash'] for x in seen}
    vs={v for s in previous() for v in s['hash_v']}|{v for x in seen for v in x['vhash']}
    old={x['sha_initial'] for x in seen}
    assert len(rows)==48 and len(set(h))==48 and len({x["hash"] for x in rows}-keys)==48
    assert len({x["sha_initial"] for x in rows}-old)==48
    assert len({v for x in rows for v in x["vhash"]}-vs)==1440
    Path('checks/address_receipt.json').write_text(json.dumps(rows,indent=2)+'\n')
    out=Path('results/address');out.mkdir(exist_ok=True)
    for t in ('044','056'):
        ids=[];rank=[];cells=[];times=[]
        for r in rows:
            if r['T']!=t:continue
            k=r['id']
            with np.load(root/f'T{t}_{k}.npz',allow_pickle=False) as z:
                assert sha(z['rank'])==r['sha_rank'] and r==json.loads(str(z['meta']))
                keep=z['species']==0
                a=z['rank'][:,keep]
                assert np.all(np.sort(a,axis=1)==np.arange(1,3278))
                ids.append(k);cells.append(z['cells'][keep]);rank.append(a);times.append(r['t'])
        assert len(ids)==24
        for mode,sl in [('first',slice(0,8)),('last',slice(8,30))]:
            np.savez_compressed(out/f"T{t}_{mode}.npz",id=ids,rank=np.asarray(rank)[:,sl],cell=cells,time=times)
    print("All 48 and 1440 released flights verified.",flush=True)
if __name__=='__main__':
    if sys.argv[1]=='names':getnames()
    else:
        assert sys.argv[1]=='retrieve';read()

