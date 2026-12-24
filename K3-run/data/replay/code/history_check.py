"""Reconstruct the two superseded objects in the auxiliary hash registers.
Run in the offline replay package or original tree with assertions enabled.
Uses the saved molecular reductions. Never rewrites a source or a result.
"""
import json, hashlib, tempfile, warnings
from pathlib import Path
import numpy as np
import glass_summary as records

def digest(b):
    return hashlib.sha256(b).hexdigest()
def ref(filename,name):
    return next(a.split()[0] for a in Path(filename).read_text().splitlines() if a.split()[-1]==name)
def audit():
    if not __debug__: raise RuntimeError("Run without -O")
    program=Path("code/split_marks.py")
    old="split.json"
    new="split_decision.json"
    text=program.read_text()
    assert text.count(new)==1
    before=ref('audit/t36.sha256',str(program))
    after=ref('audit/t36_namefix.sha256',str(program))
    assert digest(text.replace(new,old).encode())==before
    assert digest(program.read_bytes())==after
    out={'t36':dict(before=before,after=after,sole_string_change=[old,new],
           original_summary_retained=Path("results/tuned/split.json").is_file())}
    key="results/summary/cell_times.csv"
    record=records.combine('cells')
    g=record.noise.eq(0)
    changed=record.loc[g,['Bw','gapw']].abs()
    assert (record.loc[g,'Dw']==0).all() and (changed<1.e-11).all().all()
    assert (record.loc[~g,'Bw']>0).all()
    keys=['g','T','sub','mode','lag','endpoint','d']
    fields='ncell nbar D noise gap Dw Bw gapw rk1 rk2 chiCell BCell'.split()
    Path('build').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir='build') as root:
        records.out=Path(root)
        path=Path(root)/'cell_times.csv'
        with warnings.catch_warnings(record=True) as warn:
            warnings.simplefilter('always',RuntimeWarning)
            initial=records.emit(record,keys,fields,['witness'],'cell_times')
        initial_id=digest(path.read_bytes())
        assert initial_id==ref('audit/aggregate_initial.sha256',key)
        record.loc[g,['Bw','gapw']]=0.
        final=records.emit(record,keys,fields,['witness'],'cell_times')
        assert path.read_bytes()==Path(key).read_bytes()
        final_id=digest(path.read_bytes())
        diff=~((initial==final)|(initial.isna()&final.isna()))
        updated=diff.any(axis=1)
        assert not int(final.loc[updated,'endpoint'].sum())
        assert set(final.loc[updated,'measure'])<={'Bw','gapw','discordance_floor'}
        out['early_cells']=dict(input_rows=len(record),zero_noise=int(g.sum()),
                 max_absolute_residue=float(changed.to_numpy().max()),
                 summary_rows=len(initial),changed_summaries=int(updated.sum()),
                 changed_fields=sorted(diff.columns[diff.any(axis=0)].tolist()),
                 changed_measures=sorted(set(final.loc[updated,'measure'])),
                 warnings_seen=sorted(set(str(i.message) for i in warn)),
                 terminal_rows_changed=0,initial=initial_id,current=final_id)
    print(json.dumps(out,indent=2))

if __name__=='__main__':audit()

