"""Aggregate locked G1–G4 and C5–C6. Run only after the last molecular reduction.
No retuning. Resampling units are starting configurations sorted by ID within group.
"""
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
import math,sys,json,hashlib
from glass_analyze import ka
from clock_statistics import mutual,moments
root=Path('results')
out=root/'summary'
temperatures={1:['044','04685','050','056'],2:['04685','050','056'],3:['050'],4:['050']}
def read(a):
    return pd.read_csv(a,dtype={'T':str})
def combine(end):
    files=[root/f'KA/G{g}_{t}_{end}.csv' for g in temperatures for t in temperatures[g] if g!=4 or end in ('stats','cells')]
    return pd.concat([read(f) for f in files],ignore_index=True)
def ac1(x):
    if len(x)<4 or np.std(x)<1.e-12 or min(np.std(x[1:]),np.std(x[:-1]))<1.e-12:return np.nan
    return np.corrcoef(x[1:],x[:-1])[0,1]
@lru_cache(None)
def idx(n,g,t,b):
    rng=np.random.default_rng([620429,int(t),g,b])
    loc=rng.integers(0,n,size=(5000,int(np.ceil(n/b))))
    return ((loc[:,:,None]+np.arange(b))%n).reshape(5000,-1)[:,:n]
def emit(frame,keys,cols,add,name):
    rows=[]
    for key,a in frame.groupby(keys,dropna=False,sort=True):
        a=a.sort_values('id')
        assert a.id.is_unique,(key,len(a))
        header=dict(zip(keys,key));n=len(a)
        g,t=header['g'],header.get('T','050')
        ok=[s for s in cols if s in a and not a[s].isna().all()]
        X=a[ok].to_numpy(dtype=float)
        def calc(Y):
            dic=dict(zip(ok,Y.T))
            if 'ratio' in add and 'G' in ok:
                cc=dic['chi']
                dic['fraction']=np.divide(dic['G'],cc,where=cc>0,out=np.full_like(cc,np.nan))
            if 'witness' in add:
                dic['discordance_floor']=np.maximum(0.,np.sqrt(dic['Dw'])-np.sqrt(dic['Bw']))**2
            return dic
        pt=calc(np.nanmean(X,axis=0,keepdims=True))
        dic={s:{**header,'measure':s,'n':n,'mean':z[0],
                'autocorr':ac1(a[s].to_numpy()) if s in ok else np.nan} for s,z in pt.items()}
        if n>=4:
            for b in [1,2,4]:
                id0=idx(n,g,t,b)
                valid=np.isfinite(X)
                if valid.all():V=X[id0].mean(1)
                else:
                    num=np.where(valid,X,0)[id0].sum(1);den=valid[id0].sum(1)
                    V=num/np.where(den,den,np.nan)
                for s,v in calc(V).items():
                    if np.any(np.isfinite(v)):
                        l,h=np.nanquantile(v,[.025,.975])
                        dic[s].update({f'lo{b}':l,f'hi{b}':h})
        for s in ok:dic[s]['valid']=a[s].count()
        rows.extend(dic.values())
    r=pd.DataFrame(rows)
    r.to_csv(out/(name+'.csv'),index=False)
    return r
def tests():
    decisions=[]
    def record(L,g,label,ev,nsh):
        decisions.append(dict(family=L,g=g,claim=label,log10_e=float(ev),gate=nsh,local=int(ev>=np.log10(nsh)),
                              simultaneous=int(ev>=np.log10(380))))
    pr=[]
    for g,t in [(2,'050'),(1,'044'),(4,'050')]:
        v=read(root/f'KA/G{g}_{t}_tests.csv')
        for a in v.itertuples():
            k=a.test;d=a.d;sub=a.sub;mode=a.mode
            name=f'{k}_{mode}_'+('A' if sub else 'all')
            if g==2 and k in ('order','rank1','rank2') and not sub and mode=='raw' and d:
                pr.append(dict(test=k,d=d,log10_e=a.logE,cut180=int(a.logE>=math.log10(180)),
                               all28=int(a.logE>=math.log10(560))))
            if d:continue
            if (g in (1,2) and k in ('fixed','far')):record('06',g,name,a.logE,80)
            elif g==2 and k in ('order','rank1','rank2'):record('07',g,name,a.logE,60)
            elif g==4 and mode in ('raw','y') and k in ('order','fixed'):record('08',g,name,a.logE,80)
    for g in (2,4):
        for a in read(root/f'colors/G{g}_tests.csv').itertuples():
            if a.test=='order' and a.mode=='raw':record('13',g,f'ordered_{a.q}_colors',a.logE,80)
        for a in read(root/f'depth/G{g}_curve.csv').itertuples():
            if a.m==1:record('14',g,f'm1_{a.kind}',a.logE,80)
    r=pd.DataFrame(decisions)
    assert r.groupby('family').size().to_list()==[4,3,4,4,4] and len(pr)==9
    assert not r[['family','g','claim']].duplicated().any()
    for v in [140,220,300,560]:r[f'cut{v}']=(r.log10_e>=np.log10(v)).astype(int)
    r.to_csv(out/'decisions.csv',index=False)
    pd.DataFrame(pr).to_csv(out/'subscales.csv',index=False)
def shared():
    rows=[]
    for g in (2,4):
        a=read(root/f'colors/G{g}_signed.csv')
        with np.load(root/f'colors/G{g}_shared.npz') as s:
            X=s['per_start']
        assert X.shape==(16,3,129)
        for j,d in enumerate((1,2,4)):
            r=a[a.d==d].sort_values('id')
            dat=X[:,j,:]
            assert np.allclose(dat[:,0],r.trial0) and np.allclose(dat[:,1:].mean(1),r.auxmean)
            color=dat[:,1:].mean(0)
            rows.append(dict(g=g,d=d,direct=r.direct.mean(),paired=r.paired.mean(),trial0=r.trial0.mean(),
                             replay_mean=color.mean(),color_sd=color.std(ddof=1),
                             color_se=color.std(ddof=1)/np.sqrt(len(color)),p025=np.quantile(color,.025),p975=np.quantile(color,.975)))
    pd.DataFrame(rows).to_csv(out/'shared.csv',index=False)
def halfstep():
    rows=[]
    for g in (2,3):
        for ix in (1,26):
            _,_,_,H,_,aux=ka(g,'050',ix)
            for l,v in enumerate(H):
                h,mu=mutual(v[:8])
                rows.append(dict(g=g,id=ix,lag=l,time=aux['times'][l],**moments(h,mu)))
    pd.DataFrame(rows).to_csv(out/'halfstep.csv',index=False)
def effects():
    s=combine('stats'); keys=['g','T','sub','mode','lag','endpoint']
    cols='t k Q chi I B G ceiling C2 B2 G2 C4 B4 G4 C6 B6 G6 contrast rec sharp tail1 tail2 tail4 tail6 MSD com_max k_sd'.split()
    r=emit(s,keys,cols,['ratio'],'times')
    r.query('endpoint==1').to_csv(out/'endpoint.csv',index=False)
    c=combine('cells')
    # When no home changes and there are no reciprocal hits, both true
    # weighted terms are exactly zero. A Gram difference can leave signed
    # roundoff. Enforce this identity only for these descriptive rows.
    z=c.noise.eq(0)
    assert (c.loc[z,'Dw']==0).all() and (c.loc[z,['Bw','gapw']].abs()<1.e-11).all().all()
    assert (c.loc[~z,'Bw']>0).all()
    c.loc[z,['Bw','gapw']]=0.
    R=emit(c,keys+['d'],'ncell nbar D noise gap Dw Bw gapw rk1 rk2 chiCell BCell'.split(),['witness'],'cell_times')
    R.query('endpoint==1').to_csv(out/'cell_end.csv',index=False)
    u=combine('shells')
    u=u.merge(s[keys+['id','k']],on=['g','T','sub','mode','lag','id'],how='left',validate='many_to_one')
    u['rho']=u['cov']*u.k/u.ordered
    emit(u,keys+['shell'],['ordered','cov','raw','rec','excess','rho'],[],'shells')
    z=combine('controls')
    emit(z,['g','T','sub','control'],cols+['sd_x','rho_x','residual'],['ratio'],'controls')
    for suff,cc,ak in [('statistics',['H','Y','J2','D','budget','G'],['mode','q']),('signed',['direct','paired','trial0','auxmean','auxse'],[])]:
        a=pd.concat([read(root/f'colors/G{g}_{suff}.csv') for g in (2,4)])
        emit(a,['g','d']+ak,cc,[],'color_'+suff)
    # Paired configuration contrasts at unchanged IDs.
    def delta(src,zz,base,other,cols):
        m=src[zz+['mode']+cols]
        a=m[m['mode']==base].set_index(zz)[cols]
        b=m[m['mode']==other].set_index(zz)[cols]
        assert a.index.is_unique and b.index.is_unique and set(a.index)==set(b.index)
        return (b-a).reset_index().assign(comparison=other+'-minus-'+base)
    u=s[s.g==4].copy()
    v=c[c.g==4].copy()
    p=['g','T','id']
    for src,zz,hh,gg in [(u,p,'Q chi I B G'.split(),'paired'),(v,p+['d'],'D noise gap Dw Bw gapw rk1 rk2'.split(),'paired_cells')]:
        a=pd.concat([delta(src,zz,b,e,hh) for b,e in [('raw','average'),('raw','y'),('iid','waves')]])
        emit(a,[x for x in zz if x!='id']+['comparison'],hh,[],gg)
    halfstep()
    shared()
def manifest(where):
    files=[p for g in ('KA','colors','depth') for p in sorted((root/g).glob('*')) if p.is_file()]
    rows=[hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p) for p in files]
    if not where.exists():where.write_text('\n'.join(rows)+'\n')
    else:assert where.read_text().splitlines()==rows
if __name__=='__main__':
    out.mkdir(exist_ok=True)
    assert json.loads((root/'KA/check_G4.json').read_text())['summary']['failed']==0
    if '--seal' in sys.argv:manifest(Path('audit/molecular_inputs.sha256'))
    tests()
    effects()

