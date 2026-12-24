from glass_inputs import entry,prep,Path,json,ThreadPoolExecutor
g4ids=[13+i*25 for i in range(16)]
if __name__=='__main__':
    locks=[dict(T='050',id=k,group=4,**entry('050',k)) for k in g4ids]
    s=Path('checks/KA_G4starts.json')
    text=json.dumps(locks,indent=1)+'\n'
    if s.exists():assert s.read_text()==text
    else:s.write_text(text)
    jobs=[('050',k) for k in g4ids if not Path(f'data/starts/T050_{k}.npz').exists()]
    with ThreadPoolExecutor(3) as p:list(p.map(prep,jobs))
