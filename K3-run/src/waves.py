"""Longitudinal and transverse smooth alternatives fitted without the rank endpoints."""
from itertools import product
import numpy as np
from pathlib import Path
from measure import *
from pilot import aggregate,ka_load,outpath,write_json,csvout
import json,sys,time

def wave_set(d,cut=4):
    return np.array([n for n in product(range(-cut,cut+1),repeat=d)
                   if 0<sum(y*y for y in n)<=cut**2 and next((x for x in n if x),-1)>0],float)
def design(x,L,cut=4):
    h=wave_set(x.shape[1],cut);b=(h*h).sum(1).astype(int)
    angle=((x%L)*(2*np.pi/L))@h.T
    return (b,h/np.sqrt(b[:,None]),np.cos(angle),np.sin(angle))
def fieldcoef(u,design):
    b,h,c,s=design
    r=u-u.mean(axis=0)
    l,n,d=u.shape
    a=r.transpose(1,0,2).reshape(n,l*d)
    # Per-mode coefficient divided by sqrt(n). Both sine and cosine retained.
    y=np.stack([(q.T@a).reshape(len(h),l,d) for q in (c,s)])/np.sqrt(n)
    return y
def spectrum(u,des):
    b,h,c,s=des
    y=fieldcoef(u,des)
    along=np.einsum('pmld,md->pml',y,h)
    long=(along*along).sum((0,2))/(len(u)-1)
    transverse=(y*y).sum((0,2,3))/(len(u)-1)-long
    vals=np.array([[long[b==m].mean(),transverse[b==m].mean()] for m in np.unique(b)])
    return vals
def fit_shells(spec,variance,n,dim,shells):
    # A mode of expected squared amplitude a adds approximately n*a/2 to S.
    # The uncoordinated part already supplies one-site fluctuations at every k.
    # Average over all directions in each cubic shell.
    powers=np.maximum(0,spec-variance*np.array([1,dim-1])/dim)*(2/n)
    return powers[np.searchsorted(np.unique(shells),shells)]
def sample_field(des,powers,l,key):
    b,h,c,s=des
    d=h.shape[1];n=len(c)
    gen=rng(*key)
    keep=powers.sum(1)>0
    if not np.any(keep):return np.zeros((l,n,d))
    h=h[keep]
    p=powers[keep]
    a=gen.standard_normal((2,len(h),l,d))
    long=np.einsum('pmld,md->pml',a,h)[...,None]*h[None,:,None,:]
    coeff=long*np.sqrt(p[None,:,None,0:1])+(a-long)*np.sqrt(p[None,:,None,1:2]/(d-1))
    result=c[:,keep]@coeff[0].reshape(len(h),-1)
    result+=s[:,keep]@coeff[1].reshape(len(h),-1)
    return result.reshape(n,l,d).transpose(1,0,2)
def add_wave(u,mu,var,des,powers,key):
    # Keep conditional mean and compensate the private part for the imposed wave variance.
    energy=powers.sum()
    factor=np.sqrt(np.clip(1-energy/np.maximum(var,1.e-30),0,1))
    v=sample_field(des,powers,len(u),key)
    v+=mu[None]+(u-mu[None])*factor[None,:,None]
    return v
def diagnostics(a,b,z,spec,fit,des,cut):
    rows=[]
    for t in np.unique(z):
        m=z==t
        u=np.linalg.norm(a[:,m],axis=-1);v=np.linalg.norm(b[:,m],axis=-1)
        q=[.1,.5,.9]
        ratio=np.quantile(v,q)/np.quantile(u,q)
        r=np.corrcoef(u.mean(0),v.mean(0))[0,1]
        rows.append(dict(species=int(t),q10=float(ratio[0]),q50=float(ratio[1]),q90=float(ratio[2]),prop_r=float(r)))
    shells,counts=np.unique(des[0],return_counts=True)
    take=shells<=cut**2
    powers=[dict(n2=int(m),long_MD=float(x),trans_MD=float(y),long_E=float(p),trans_E=float(q))
       for m,(x,y),(p,q) in zip(shells,spec,fit) if m<=cut**2]
    ratio=(fit[take].sum(1)@counts[take])/(spec[take].sum(1)@counts[take])
    return rows,powers,float(ratio)
def match_single(group,t,i,x,z,L,u,lag,c,G,controls=(2,4),stress=False,pack=True):
    out=outpath(group,t)/'elastic';out.mkdir(exist_ok=True)
    p=out/f'{i}.json'
    if p.exists():return json.loads(p.read_text())
    l,n,d=u.shape
    des=design(x,L)
    spec=spectrum(u,des)
    mu=u.mean(0)
    # Empirical residual variance of one draw (resampling without replacement across launches).
    var=np.var(u,axis=0).sum(1)
    powers=fit_shells(spec,var.mean()*l/(l-1),n,d,des[0])
    key=(group,t,i,'pilot-E')
    noise=private(u,*key,'private')
    g=k.geometry(z,c)
    rows=[];margins=[];spectra=[];masks={}
    for cut in list(controls)+([0] if stress else []):
        label='E'+str(cut) if cut else 'half'
        pref=dict(group=group,state=t,id=i,lag=lag,arm=label)
        if cut:
            modes=powers*(des[0]<=cut**2)[:,None]
        else:
            # An illustrative axial field with exactly half the mean variance in expectation.
            modes=np.zeros_like(powers)
            modes[des[0]==1,:]=.5*var.mean()*np.array([1,d-1])/(d*d)
        v=add_wave(noise,mu,var,des,modes,(*key,label))
        fit=spectrum(v,des)
        mr,sp,ratio=diagnostics(u,v,z,spec,fit,des,cut or 1)
        margins.extend([{**pref,**r} for r in mr]);spectra.extend([{**pref,**r} for r in sp])
        for view,graph in [('raw',None),('cage',G)]:
            a=scorevec(v,z,c,graph,geo=g)
            stat,h=summarize(a)
            rows.append(dict(**pref,view=view,**stat,power_ratio=ratio,wave_fraction=modes.sum()/var.mean(),oversupply=(var<modes.sum()).mean()))
            masks[label+'_'+view]=h
        if pack:
            s,_,_=grouped(x,v,L,c)
            rows.append(dict(**pref,view='group',**summarize(s)[0],power_ratio=ratio,wave_fraction=modes.sum()/var.mean(),oversupply=(var<modes.sum()).mean()))
    data=dict(rows=rows,margins=margins,spectra=spectra)
    np.savez_compressed(out/f'{i}.npz',**masks)
    write_json(p,data)
    return data
def report_waves(group,t,ids):
    out=outpath(group,t)
    target=out/'elastic'
    data=[json.loads((target/f'{i}.json').read_text()) for i in ids]
    obs=[json.loads((out/f'{i}.json').read_text())['rows'] for i in ids]
    for what in ['rows','spectra','margins']:
        csvout(target/(what+'.csv'),[r for j in data for r in j[what]])
    res=[]
    for row in data[0]['rows']:
        arm,view=row['arm'],row['view']
        rows=[next(r for r in j['rows'] if r['arm']==arm and r['view']==view) for j in data]
        actual=[next(r for r in j if r['view']==view) for j in obs]
        X=[[a['W'],a['D'],e['W'],e['D']]for a,e in zip(actual,rows)]
        means=aggregate(rows);md=aggregate(actual)
        contrast=k.paired_log_interval(X,[1,-1,-1,1],alpha=.05) if len(X)>=5 else dict(ratio=md['Xi']/means['Xi'])
        res.append(dict(arm=arm,view=view,starts=len(ids),**means,**contrast,**{z:float(np.mean([r[z]for r in rows]))for z in ('power_ratio','wave_fraction','oversupply')}))
    csvout(target/'summary.csv',res)
    print(group,t,'E arm, view, Xi, power ratio',[(r['arm'],r['view'],round(r['Xi'],3),round(r['power_ratio'],2))for r in res],flush=True)
def run_ka(group):
    for t in (['04685','056'] if group.startswith('G6') else ['044','056']):
        ids=sorted(int(p.stem) for p in outpath(group,t).glob('*.json') if p.stem.isdigit())
        assert len(ids)==dict(G6=16,G8=40,G10=32)[group]
        for j,i in enumerate(ids):
            x,z,L,u,lag=ka_load(group,t,i)
            c=k.cells_at(x,L,4);G=average_graph(x,L,cutoff=1.64*L/16)
            match_single(group,t,i,x,z,L,u,lag,c,G,stress=True)
            if j%8==0:print(group,t,j+1,flush=True)
        report_waves(group,t,ids)
if __name__=='__main__':
    for group in sys.argv[1:]:run_ka(group)
