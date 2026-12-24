"""One-off recovery audit of a Windows checkpoint sharing conflict."""
from pathlib import Path
from audit import *
d=hsdir(.58,'dev',3)
assert 'NVT 40000 100000' in Path('logs/prepare-3-restart.txt').read_text()
with np.load('logs/ch3-prev.npz') as last,np.load('logs/ch3-pending.npz')as copy,np.load(d/'block_040000.npz')as again:
    assert int(last['stats'][-1,0])==39500 and int(copy['stats'][-1,0])==40000
    np.testing.assert_array_equal(last['stats'],copy['stats'][:-1])
    assert last['source']==copy['source'] and str(last['source'])==digest(d/'last.sph')
    for k0 in ['x','v']:np.testing.assert_array_equal(copy[k0],again[k0])
    record=dict(utc=now(),start='HS58/dev/003',saved=39500,regenerated=40000,
         position_hash=fingerprint(again['x']),velocity_hash=fingerprint(again['v']),both_bitwise_equal=True,
         old_digest=digest('logs/ch3-pending.npz'),new_digest=digest(d/'block_040000.npz'))
    if (d/'start.npz').exists():
        with np.load(d/'nvt.npz') as final:np.testing.assert_array_equal(final['stats'][:80,:8],copy['stats'][:,:8])
        record['same_physical_statistics']=True
    write_json('results/HS58/restart.json',record) if Path('results/HS58').exists() else write_json('results/restart.json',record)
    print(record)
