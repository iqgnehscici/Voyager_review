"""Confidence limits, effect-size screens and decisions on disjoint structures."""
import json,sys,time
import numpy as np
from pathlib import Path
from functools import lru_cache
from pilot import aggregate,csvout,write_json
from measure import permute_p
import k3_tools as k
def indexed(out):
    names=sorted(q for q in out.glob('*.json') if q.stem.rsplit('-',1)[-1].isdigit())
    records=[json.loads(q.read_text())for q in names]
    files=[p.with_suffix('.npz')for p in names]
    assert dates_unique(records)
    return records,files
def dates_unique(records):
    return len(records)>0 and len(set((r['role'],r['id']) for r in records))==len(records)
def table(records):
    data={}
    for j,rec in enumerate(records):
        for r in rec['rows']:
            data.setdefault((r['arm'],r['view']),[]).append(r)
    assert all(len(x)==len(records) for x in data.values())
    return data
def corr(suff):
    x,y,c=np.moveaxis(suff,-1,0)
    return c/np.sqrt(np.maximum(1.e-30,x*y))
def adequacy(out):
    records,files=indexed(out)
    with np.load(files[0]) as f:
        labels=['MD']+sorted(q[:-7] for q in f.files if q.endswith('_length') and q!='MD_length')
        shell,count=np.unique(f['shells'],return_counts=True)
        species=np.unique(f['z'])
    props={};powers={};ll=[]
    for file in files:
        with np.load(file) as f:
            ll.append(f['split'])
            for a in labels:
                props.setdefault(a,[]).append(f[a+'_prop'])
                powers.setdefault(a,[]).append(f[a+'_spec'])
    half=np.mean(corr(np.sum(ll,axis=0).transpose(0,2,1)),axis=1)
    ceil=np.sqrt(2*np.maximum(0,half)/(1+np.maximum(0,half)))
    mean_power={a:np.mean(powers[a],axis=0)for a in labels}
    ref={};margins=[];spectra=[];screens={}
    for label in labels:
        prop=corr(np.sum(props[label],axis=0))
        # Keep one species and candidate at a time. Quantiles pool individual draws.
        good=True
        for j,t in enumerate(species):
            values=[]
            for file in files:
                with np.load(file)as f:
                    values.append(f[label+'_length'][:,f['z']==t].ravel())
            q=np.quantile(np.concatenate(values),[.1,.5,.9],overwrite_input=True);del values
            if label=='MD':ref[j]=q
            rel=q/ref[j]
            keep=bool(half[j]>0 and prop[j]>=.9*ceil[j] and np.max(abs(rel-1))<=.10)
            good=good and keep
            margins.append(dict(arm=label,species=int(t),q10=q[0],q50=q[1],q90=q[2],r10=rel[0],r50=rel[1],r90=rel[2],
                 correlation=prop[j],split_half=half[j],ceiling=ceil[j],relative_corr=prop[j]/ceil[j] if ceil[j]>0 else None,adequate=keep))
        for j,m in enumerate(shell):
            a=mean_power[label][j];b=mean_power['MD'][j]
            spectra.append(dict(arm=label,n2=int(m),longitudinal=a[0],transverse=a[1],long_ratio=a[0]/b[0],trans_ratio=a[1]/b[1],total_ratio=a.sum()/b.sum()))
        plimit=int(label[1:]) if label in ('E2','E4') else 4
        sel=shell<=plimit**2
        observed=count[sel]@mean_power['MD'][sel].sum(1)
        ratio=count[sel]@mean_power[label][sel].sum(1)/observed
        screens[label]=dict(marginal=good,spectrum_ratio=float(ratio),adequate=bool(good and (label not in ['E2','E4'] or abs(ratio-1)<=.20)))
    csvout(out/'marginals.csv',margins);csvout(out/'spectra.csv',spectra)
    write_json(out/'screens.json',screens)
    return screens
def data_panel(records,files,view):
    rows=table(records)['MD',view]
    panel=[]
    for r,file in zip(rows,files):
        s={key:r[key]for key in ('a1','B_D','L1','M','rho')}
        with np.load(file) as q:
            for v in ('W','D','Q'):s[v]=q['MD_'+view+'_'+v]
        panel.append(s)
    return panel
def bounds(records,files,view,alpha):
    panels=data_panel(records,files,view)
    size=len(panels[0]['W'])
    l=int((1+np.sqrt(1+8*size))//2)
    a=max(s['a1']for s in panels)
    u=1.1/.9*a if view=='raw' else 1.
    vals=k.test_xi(panels,l,threshold=u)
    low=k.lower_xi(panels,l,alpha)
    return dict(view=view,launches=l,starts=len(panels),**vals,lower=low,criterion=u,excludes=bool(low>u),alpha=alpha,
        forced_error=max(0.,(low-a)/(low+a)),stronger=bool(low>a),
        excluded_budgets=[h for h in range(1,28) if max(k.reach_ceiling(s,h)for s in panels)<low])
def ci(rows,coefs,alpha):
    m=np.array(rows,float)
    try:
        out=k.paired_log_interval(m,coefs,alpha=alpha)
    except ValueError as exc:
        if 'inconclusive' not in str(exc):raise
        out=dict(ratio=float(np.exp(np.log(m.mean(0))@coefs)),lower=None,upper=None,warning=str(exc))
    loo=m.sum(0)-m
    vals=np.exp(np.log(loo)@coefs)
    out.update(loo_low=float(vals.min()),loo_high=float(vals.max()),influence_sd=float(np.std(m/m.mean(0)@coefs,ddof=1)))
    return out
def decision(out,alpha=.01,perm=False,formal=False):
    records,files=indexed(out);blocks=table(records)
    assert len(records)>=3
    sums=[];rows=[];angles=[]
    for (arm,view),data in blocks.items():
        q=aggregate(data)
        for col in ['W','D','Xi']:q['sd_'+col]=float(np.std([r[col]for r in data],ddof=1))
        if 'panel_W' in data[0]:
            q['frac_panel']=float(sum(r['loss']for r in data)/sum(r['panel_W'] for r in data))
        if data[0].get('turnover') is not None:
            aux={x:float(np.mean([v[x]for v in data]))for x in ['turnover','association','nearest_overlap'] if data[0].get(x) is not None}
            angles.append(dict(arm=arm,**aux))
        if view=='group':
            q['condition']=max(v['condition']for v in data)
            q['min_sigma']=min(v['min_sigma']for v in data)
        if perm and arm in ['MD','private','unpaired','P','E2','E4','L'] and view in ['raw','cage']:
            hits=[]
            for f in files:
                with np.load(f)as a:hits.append(a[arm+'_'+view+'_hits'])
            q['permutation_tail']=permute_p(hits,key=arm+view)
        sums.append(dict(arm=arm,view=view,starts=len(data),**q))
        rows.extend(dict(role=rec['role'],id=rec['id'],**r)for rec,r in zip(records,data))
    csvout(out/'summary.csv',sums);csvout(out/'by-start.csv',rows)
    if angles:csvout(out/'turnover.csv',angles)
    intervals=[]
    def add(arm,view,key,coef,values):
        interv=ci(values,coef,alpha)
        if interv['lower'] is None:passing=False
        elif key=='MD_over_model_Xi':passing=interv['lower']>1.2
        else:
            eps=.15 if view=='transfer' else .10
            passing=interv['lower']>1-eps and interv['upper']<1+eps
        intervals.append(dict(arm=arm,view=view,target=key,**interv,alpha=alpha,meets_margin=bool(passing)))
    for (arm,view),data in blocks.items():
        if arm=='MD':continue
        md=blocks['MD',view]
        add(arm,view,'MD_over_model_Xi',[1,-1,-1,1],[[a['W'],a['D'],b['W'],b['D']] for a,b in zip(md,data)])
        for key in ('W','D'):
            add(arm,view,key,[1,-1],[[b[key],a[key]]for a,b in zip(md,data)])
    csvout(out/'intervals.csv',intervals)
    certs=[bounds(records,files,v,alpha) for v in ('raw','group')]
    with np.load(files[0]) as f:check='MD_length'in f
    overlap=np.array([float(np.load(p)['overlap']) for p in files])
    write_json(out/'limits.json',dict(limits=certs,overlap=overlap.mean(),between_SD=overlap.std(ddof=1)))
    print('n',len(records),'overlap',round(overlap.mean(),5),'Xi/limit/cut',[(q['view'],*[round(q[k],4)for k in ['Xi','lower','criterion']])for q in certs],flush=True)
    if check:
        screens=adequacy(out)
        def ok(arms,views,targets):
            sel=[q for q in intervals if q['arm'] in arms and q['view']in views and q['target'] in targets]
            return len(sel)==len(arms)*len(views)*len(targets) and all(r['meets_margin']for r in sel)
        recovered=ok(['L'],['raw','cage'],['W','D'])
        transfer=ok(['L'],['transfer'],['W','D']) if ('L','transfer')in blocks else None
        wave=ok(['E2','E4'],['cage'],['MD_over_model_Xi'])
        wave_ok=all(screens[k]['adequate']for k in ['E2','E4'])
        condition=all(screens[k]['adequate']for k in ['P','S','L'])
        answer=dict(formal=bool(formal),screen_PSL=condition,screen_waves=wave_ok,
             raw=certs[0]['excludes'],group=certs[1]['excludes'],wave_margin=wave,
             wave_supported=wave and wave_ok,L_totals=recovered,L_transfer=transfer,
             all_scientific_criteria=all([condition,wave_ok,wave,recovered,transfer,certs[0]['excludes'],certs[1]['excludes']]))
        write_json(out/'decision.json',answer)
        print(answer,flush=True)
    return sums,intervals
if __name__=='__main__':
    for q in sys.argv[1:]:
        path=Path(q)
        decision(path,alpha=.05 if path.name=='pilot' else .01,perm=path.name=='test',formal=False)
