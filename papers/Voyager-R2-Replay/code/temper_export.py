"""Verify G5 provenance and make a reduced, portable input with one bit per self return."""
from temper_run import where,states,alljobs,ids,start,Path,np,hashlib,json
def verify():
    for ln in Path('audit/temper_pre.sha256').read_text().splitlines():
        a,p=ln.split(maxsplit=1)
        assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==a,p
    rows=json.loads(Path('audit/temper_outputs.json').read_text())
    assert len(set(r['vh'] for r in rows))==768 and len(rows)==800
    for r,j in zip(rows,alljobs(),strict=True):
        assert (r['state'],r['id'],r['b'],r['factor'])==j
        assert r['drift']<.002 and r['com']<1.e-6
        assert hashlib.sha256(where(j).read_bytes()).hexdigest()==r['sha256']
    print('drifts',max(r['drift'] for r in rows),max(r['com'] for r in rows))
def write():
    out=Path('results/replication')
    out.mkdir(exist_ok=True,parents=True)
    geo=json.loads(Path('checks/temper_geometry.json').read_text())
    for t in states:
        data=[];part=[];half=[]
        for k in ids:
            x,typ,L,_=start(t,k)
            g=next(a for a in geo if a['T']==t and a['id']==k)
            assert g['side']==L and g['minsep']>.60
            with np.load(f'data/starts/T{t}_{k}.npz',allow_pickle=False) as a:
                assert g['source_sha256']==str(a['source'])
            part.append(np.ravel_multi_index(np.floor(4*(x%L)/L).astype(int).T,(4,4,4)))
            for dtf,m in [(1,24),(2,8)]:
                if dtf==2 and k not in ids[:2]:continue
                raw=[]
                for b in range(m):
                    with np.load(where((t,k,b,dtf)),allow_pickle=False) as a:raw.append(a['h'])
                (data if dtf==1 else half).append(raw)
        np.savez_compressed(out/f'T{t}.npz',id=ids,cells=np.asarray(part,np.uint8),
                            h=np.array(data),half=np.array(half))
if __name__=='__main__':
    verify();write()
