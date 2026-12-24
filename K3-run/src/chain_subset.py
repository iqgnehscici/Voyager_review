"""Subset numerical clearance while independent chains finish. The all-chain audit supersedes this trace."""
from audit import chain,hsdir,now,sys
from pilot import csvout
from pathlib import Path
def check(state,role,first,end):
    e=float(state)
    rows=[chain(hsdir(e,role,i),e,role,i)for i in range(int(first),int(end))]
    for k in ['growth_seed','growth_hash','start_hash']:
        assert len(rows)==len({q[k]for q in rows})
    assert max(v['max_xtal'] for v in rows)<.05
    out=Path('results',f'HS{round(e*100)}','quality','batches')
    out.mkdir(parents=True,exist_ok=True)
    csvout(out/f'{role}-{first}-{end}.csv',rows)
    print(now(),state,role,first,end,'checked',len(rows),'NVT chains. Max crystal',max(v['max_xtal']for v in rows),'max pressure shift',max(abs(v['pressure_shift'])for v in rows),flush=True)
if __name__=='__main__':check(*sys.argv[1:])
