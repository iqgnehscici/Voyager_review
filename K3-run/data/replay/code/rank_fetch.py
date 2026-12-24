"""G6. Access only the frozen list of new publicly catalogued starting configurations."""
from glass_inputs import entry,prep,Path,json,ThreadPoolExecutor,cases
from temper_fetch import ids as old
ids=[19+25*j for j in range(16)]
states=['04685','056']
if __name__=='__main__':
    for t in states:
        for g in [0,1,2]:assert not set(ids).intersection(cases(t,g))
        assert not set(ids).intersection(old)
        assert not set(ids).intersection(13+j*25 for j in range(16))
    locks=[dict(T=t,id=k,group=6,**entry(t,k)) for t in states for k in ids]
    s=Path('checks/KA_G6starts.json')
    text=json.dumps(locks,indent=1)+'\n'
    if s.exists():assert s.read_text()==text
    else:s.write_text(text)
    Path('data/starts').mkdir(exist_ok=True,parents=True)
    jobs=[(t,k) for t in states for k in ids if not Path(f'data/starts/T{t}_{k}.npz').exists()]
    with ThreadPoolExecutor(3) as p:list(p.map(prep,jobs))

