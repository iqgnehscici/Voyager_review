"""Audit support of every fitted random-input channel and E trace clipping. Initial positions only."""
from copula import *
from release import setup
from pilot import write_json,csvout
from pathlib import Path
from collections import defaultdict

def recipients(dest,source,n,c):
    # Each ordered (destination, source) pair appears once. Count final recipients
    # of a source cell by cell. Zero loadings give zero recipients.
    _,ident=np.unique(c,return_inverse=True);cells=int(ident.max()+1)
    p=np.bincount(source*cells+ident[dest],minlength=n*cells).reshape(n,cells)
    a=p.max(1)
    return dict(sources=n,used=int((a>0).sum()),possible_total=int(p.sum(1).max()),
                mean_total=float(p.sum()/n),max_per_cell=int(a.max()),fraction_multi=float((a>1).mean()))

@torch.no_grad()
def detail(info,net,fit,role,i):
    tag=info['tag']
    d,x,z,L=setup(int(tag[2:])/100.,role,i)
    dev=next(net.parameters()).device
    n,kdim=x.shape
    law=net(example(x,z,L,None,dev,info['auxiliary']))
    med=median(law)
    c1=k.cells_at(x,L,3)
    c2=k.cells_at(x,L,4)
    groups,slots=site_bins(z,med,c1)
    assert np.isfinite(med).all() and len(set(zip(slots,c1)))==len(x)
    r=distance_matrix(x,L,dev)
    audit=[];flag=[]
    for arm in ('S','L'):
        for name in ('len','dir'):
            cfg=fit[arm][name]['choice']
            a=np.asarray(cfg['amp'])[groups]
            assert np.all((a>=0)&(a<=.98))
            if arm=='S':
                h=np.flatnonzero(a>0)
                s=slots[h]
                ns=int(slots.max())+1
                err=0.
            else:
                w=kernel(r,cfg['cut']).cpu().numpy().astype(float)
                err=float(abs((w*w).sum(1)-1).max())
                assert err<1e-5
                ns=n
                h,s=np.nonzero((w>0)&(a[:,None]>0))
            for side,c in ((3,c1),(4,c2)):
                v=recipients(h,s,ns,c)
                if side==3 and arm=='S':assert v['max_per_cell']<=1
                audit.append(dict(id=i,split=role,arm=arm,channel=name,side=side,radius=cfg['cut'],
                    max_abs_normalization_error=err,**v))
    # Mirror the independent moment draw from copula.stochastic, without any glass outcomes.
    gen=generator(tag,role,i,'wave-moment',dev)
    mu=(law['mu'][:,None,:]@law['frame'].transpose(1,2)).squeeze(1).cpu().numpy()
    sample=draw(law,torch.randn((n,256),generator=gen,device=dev),
                torch.randn((n,256,kdim),generator=gen,device=dev)).transpose(0,1).contiguous().cpu().numpy().astype(float)
    var=np.square(sample-mu).sum(2).mean(0)
    assert np.isfinite(var).all() and var.min()>1e-12
    for cut in (2,4):
        waves=fit['waves']
        b=float((np.array(waves['powers'])*(np.asarray(waves['shells'])<=cut**2)[:,None]).sum())
        for t in np.unique(z):
            v=var[z==t]
            q=b/v
            excess=np.maximum(b-v,0)
            present=b+v*np.clip(1-q,0,1)
            np.testing.assert_allclose(present,v+excess,rtol=2e-14)
            flag.append(dict(id=i,split=role,arm='E'+str(cut),species=int(t),sites=len(v),wave_trace=b,
                traced=float(v.sum()),over_budget=int((v<b).sum()),excess=float(excess.sum()),
                ratio_median=float(np.median(q)),ratio_max=float(q.max())))
    return audit,flag

def run(case,role,count=None):
    root=Path('models')/case
    info,model=fitted(root)
    tag=info['tag']
    assert tag in ['HS55','HS58']
    params=json.loads((root/'dependence.json').read_text())
    if role=='test':
        from freeze import verify,LOCK,obj
        verify()
        ls=roster(tag,role,obj(LOCK)[tag]['n']);assert case==tag and count is None
    else:
        assert role=='val'
        ls=info['val'][:count]
    loc=Path('results',case,role,'latent')
    loc.mkdir(parents=True,exist_ok=True)
    reach=[];wave=[]
    for r,i in ls:
        a,b=detail(info,model,params,r,i);reach.extend(a);wave.extend(b)
    csvout(loc/'support.csv',reach);csvout(loc/'clipping.csv',wave)
    groups=defaultdict(list)
    for a in reach:groups[(a['arm'],a['channel'],a['side'])].append(a)
    rs=[]
    for (arm,key,side),rows in groups.items():
        rs.append(dict(arm=arm,channel=key,side=side,starts=len(rows),
          max_per_cell=max(v['max_per_cell']for v in rows),max_total=max(v['possible_total']for v in rows),
          avg_total=float(np.mean([v['mean_total']for v in rows])),share_multi=float(np.mean([v['fraction_multi']for v in rows])),
          max_row_error=max(v['max_abs_normalization_error']for v in rows)))
    ws=[]
    for arm in ('E2','E4'):
        for t in (0,1):
            vals=[r for r in wave if r['arm']==arm and r['species']==t]
            ws.append(dict(arm=arm,species=t,starts=len(vals),clipped=sum(v['over_budget']for v in vals)/sum(v['sites']for v in vals),
                excess_relative=sum(v['excess']for v in vals)/sum(v['traced']for v in vals),
                mean_median=float(np.mean([v['ratio_median']for v in vals])),maximum=max(v['ratio_max']for v in vals)))
    csvout(loc/'reach-summary.csv',rs);csvout(loc/'wave-summary.csv',ws)
    print(now(),case,role,'reach',[(q['arm'],q['channel'],q['side'],q['max_per_cell'])for q in rs],
          'clipped',[(q['arm'],q['species'],round(q['clipped'],6))for q in ws],flush=True)
if __name__=='__main__':
    run(*sys.argv[1:3],int(sys.argv[3]) if len(sys.argv)>3 else None)
