"""Separate container byte identity from cross-platform archive header equivalence."""
import zipfile,hashlib,struct,json
from pathlib import Path
from pilot import csvout
def unix_header(p):
    a=bytearray(p.read_bytes())
    with zipfile.ZipFile(p) as z:
        i=z.start_dir
        for member in z.infolist():
            assert a[i:i+4]==b'PK\x01\x02'
            assert a[i+5]==member.create_system and member.create_system in (0,3)
            a[i+5]=3
            i+=46+sum(struct.unpack_from('<HHH',a,i+28))
        assert a[i:i+4]==b'PK\x05\x06'
    return hashlib.sha256(a).hexdigest()
def check(mode):
    refs=json.loads(Path('data/replay/audit/rank_outputs.json').read_text())
    rows=[]
    for r in refs:
        f=Path('data/G6')/mode/('%s_id%03d_r%02d_d%d.npz'%(r['state'],r['id'],r['b'],r['factor']))
        sha=hashlib.sha256(f.read_bytes()).hexdigest()
        unix=unix_header(f)
        rows.append(dict(file=f.name,exact=sha==r['sha256'],platform_normalized=unix==r['sha256'],local_sha256=sha,normalized_sha256=unix,reference_sha256=r['sha256']))
    csvout(Path('results')/('g6-'+mode+'-digests.csv'),rows)
    print(mode,len(rows),'raw',sum(r['exact'] for r in rows),'platform-normalized',sum(r['platform_normalized'] for r in rows))
if __name__=='__main__':
    for mode in ['contract-on','output']:check(mode)
