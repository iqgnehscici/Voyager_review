"""Audit independent chains, velocity keys and integrator diagnostics.
No frozen response or rank is selected on the basis of a diagnostic.
"""
from release import *
from pilot import csvout,write_json
import k3_tools as k
def fingerprint(u):
    return hashlib.sha256(np.ascontiguousarray(u).tobytes()).hexdigest()
def chain(d,eta,role,i,lag=None):
    _,x,z,L=setup(eta,role,i)
    meta=json.loads((d/'nvt.json').read_text())
    assert not meta['flags'] and meta['growth_sha256']==digest(d/'last.sph')
    assert np.array_equal(np.bincount(z),[600,1400]) and abs(np.pi/6*((1-.15*z)**3).sum()/L**3-eta)<1.e-10
    with np.load(d/'nvt.npz') as f:
        a=f['stats'];np.testing.assert_array_equal(x,f['x'])
        assert np.isfinite(a).all() and a[-1,0]==meta['steps'] and a[:,5].min()>=-1.e-7 and a[:,4].max()<1.e-7
    sn=[json.loads(p.read_text()) for p in sorted(d.glob('block_*.json'))]
    assert len(sn)==21 and meta['crystal']<=.05
    row=dict(eta=eta,role=role,id=i,elapsed=a[-1,0],T=meta['temperature'],pressure_shift=meta['pressure_shift'],
             min_gap=a[:,5].min(),max_err=a[:,4].max(),NVT_events=int(a[:,3].sum()),NVT_s=a[:,8].sum(),
             growth_seed=seed('HS',eta,role,i,'grow')%(2**32-1)+1,start_hash=fingerprint(x),growth_hash=meta['growth_sha256'],
             Sn=meta['Sn'],Sc=meta['Sc'],q6=meta['q6'],xtal=meta['crystal'],max_xtal=max(t['crystal'] for t in sn),
             cluster=max(t['largest'] for t in sn),geometry_SHA=digest(d/'start.npz'))
    for name,k0 in zip(['T','P','Q','FA'],[1,2,6,7]):
        x1,x2=np.split(a[len(a)//2:,k0],2)
        row[name+'_early']=x1.mean();row[name+'_late']=x2.mean();row[name+'_diff']=x2.mean()-x1.mean()
    for name in ['Sn','Sc','q6','crystal']:
        x1,x2=np.split(np.asarray([t[name]for t in sn[-10:]]),2)
        row[name+'_diff']=x2.mean()-x1.mean()
    c=k.cells_at(x,L,3);geo=k.geometry(z,c)
    packs=k.groups(x,L,c,10,12);gc=c[packs[:,0]];phi=k.basis(x,L)[packs]
    sv=np.linalg.svd(phi,compute_uv=False);g=k.geometry(np.zeros(len(packs),np.int32),gc)
    assert len(np.unique(packs))==packs.size and np.all(c[packs]==gc[:,None])
    row.update(a1=geo['a1'],M=geo['M'],a1_group=g['a1'],M_group=g['M'],groups=len(packs),coverage=packs.size/len(z),
           condition_max=(sv[:,0]/sv[:,-1]).max(),sigma_min=sv[:,-1].min(),B_D=geo['B_D'],B_D_group=g['B_D'])
    assert row['condition_max']<1.e8 and g['M']>g['a1'] and geo['M']>geo['a1']
    return row
def starts(eta,role,first,end):
    rows=[chain(hsdir(eta,role,i),eta,role,i)for i in range(first,end)]
    for key in ('start_hash','growth_seed','growth_hash'): assert len(set(row[key] for row in rows))==len(rows)
    assert max(t['max_xtal']for t in rows)<=.05
    root=Path('results',f'HS{round(eta*100)}','quality');root.mkdir(exist_ok=True,parents=True)
    csvout(root/f'{role}-starts.csv',rows)
    meth={}
    for key in rows[0]:
        if isinstance(rows[0][key],(int,float,np.number)):
            f=np.array([q[key]for q in rows])
            meth[key]=dict(mean=f.mean(),min=f.min(),max=f.max(),SD=f.std(ddof=1))
    write_json(root/f'{role}-starts.json',meth)
    print(now(),eta,role,len(rows),'structures, pilot or pre-outcome checks',flush=True)
    print({k:round(meth[k]['mean'],6)for k in ['T','P_early','P_late','Q_early','Q_late','FA_early','FA_late','Sn','Sc','q6','xtal','coverage','a1','a1_group']})
    print('maxima',{k:round(meth[k]['max'],10)for k in ['max_err','max_xtal','cluster','condition_max']},'cost',meth['NVT_s']['mean'],flush=True)
def launch(eta,role,i,j,arm):
    d,x,z,L=setup(eta,role,i)
    p=d/(f'cal{j}.npz' if arm=='cal' else f'{arm}/{j:02}.npz')
    key=('HS',eta,role,i,'calibration' if arm=='cal' else 'production',j)
    with np.load(p)as a:
        v=a['v'];obs=a['curve'];times=a['times']
        np.testing.assert_array_equal(v,velocities(len(z),*key))
        assert abs((v*v).mean()-1)<1e-12 and np.linalg.norm(v.mean(0))<1.e-12
        b=a['blocks'];s=np.vstack([a['stats'],b[:,1:-1]])
        record=dict(eta=eta,role=role,id=i,arm=arm,launch=j,velocity_seed=seed(*key),velocity_sha=fingerprint(v),file_sha=digest(p),
             energy_drift=abs(s[:,0]-1).max(),com_speed=s[:,1].max(),duration=times[-1],min_gap=min(s[:,4].min(),b[:,-1].min()),
             collision_error=s[:,5].max(),events=int(b[:,3].sum()),grazing=int(b[:,10].sum()),seconds=float(a['elapsed']))
        assert record['energy_drift']<1.e-8 and record['com_speed']<1.e-8 and record['min_gap']>=-1.e-7 and record['collision_error']<1.e-7
        if arm!='cal':
            u=a['u'];assert u.shape==(len(times),len(x),3)
            np.testing.assert_array_equal(times,getlag(eta)*np.array([.01,.1,1.,3.])[:len(times)])
            np.testing.assert_array_equal(calc(u,z),obs)
            record['response_sha']=fingerprint(u)
            record['primary_sha']=fingerprint(u[:3])
            if 'primary_hash'in a:
                assert str(a['primary_hash'])==record['primary_sha']
                record['checkpoint_sha']=str(a['checkpoint_hash'])
            record['com_displacement']=np.linalg.norm(u.mean(1),axis=-1).max()
            record['max_displacement']=np.linalg.norm(u,axis=-1).max()
            # Check the actual measured coordinate record, independently of the event engine.
            record['endpoint_gap']=overlap_check(x+u[2],z,L)
            for stage,num in enumerate(['early','middle','main','late'][:len(times)]):
                for var,y in zip(['overlap','FsA','mean','A','B'],obs[stage]):record[num+'_'+var]=y
        return record
def launches(eta,role,first,end,arm):
    n=2 if arm=='cal' else (12 if role=='train' else 24)
    root=Path('results',f'HS{round(eta*100)}','quality')
    rows=[launch(eta,role,i,j,arm) for i in range(first,end) for j in range(n)]
    assert len(set(q['velocity_sha']for q in rows))==len(rows)
    if arm!='cal':assert len(set(q['response_sha'] for q in rows))==len(rows)
    csvout(root/f'{role}-{arm}.csv',rows)
    stats=dict()
    if arm!='cal':
        # A partial late series may include only a fixed prefix of *complete* starts.
        assert len(set(q['primary_sha']for q in rows))==len(rows)
        late=np.array(['late_overlap'in q for q in rows],bool).reshape(-1,n)
        assert np.all(late==late[:,:1]) and not (np.diff(late[:,0].astype(int))>0).any()
    for key in rows[0]:
        if isinstance(rows[0][key],(int,float,np.number)) and key not in ['velocity_seed','id','launch','eta']:
            a=np.array([t[key] for t in rows if key in t])
            if len(a)!=len(rows):assert key.startswith('late_')
            stats[key]=dict(mean=a.mean(),min=a.min(),max=a.max(),starts=len(a)//n,
                            between=a.reshape(-1,n).mean(1).std(ddof=1) if len(a)>n else None)
    write_json(root/f'{role}-{arm}.json',stats)
    print(now(),eta,role,arm,len(rows),'records, max drift',stats['energy_drift']['max'],'max com',stats['com_speed']['max'],'seconds/launch',stats['seconds']['mean'],'mean overlap',stats.get('main_overlap',{}).get('mean'),flush=True)
if __name__=='__main__':
    eta,role,first,end,*kinds=sys.argv[1:]
    for kind in kinds:
        args=float(eta),role,int(first),int(end)
        if kind=='starts':starts(*args)
        elif kind in ('nve','cal','alt'):launches(*args,kind)
        else:raise ValueError(kind)
