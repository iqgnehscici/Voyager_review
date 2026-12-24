"""Run the locked molecular reductions. Selections, starts and lags fixed by 06–08.
All tests are at fixed temperature and final selected index, not after a lag search.
"""
import argparse,sys,json,hashlib,csv,time
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from glass_reduce import filename
from glass_inputs import cases
from clock_statistics import (sample,mutual,fixedbets,clockstats,logmean,
                              moments,moments_all,edge_sums,grid,within,DSET,cells)
out=Path('results/KA')
temps=['044','04685','050','056']
def table(p,rows):
    assert rows
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with Path(p).open('w',newline='') as f:
        w=csv.DictWriter(f,keys,lineterminator='\n')
        w.writeheader();w.writerows(rows)
def atgrid(T,n,idx):
    i=temps.index(T)
    assert (169,144,136,136)[i]==n and idx<n
    p=np.exp(-(np.arange(n)-[139,96,75,54][i])**2/32)
    return np.log(.95*p[idx]/p.sum()+.05/n),-np.log(n)
def ka(g,T,k):
    f=filename(g,T,k)
    info=json.loads(f.with_suffix('.json').read_text())
    assert info['reduction_sha256']==hashlib.sha256(f.read_bytes()).hexdigest() and info['exact_grid']
    with np.load(f,allow_pickle=False) as a:
        hh=a['hits']
        assert len(hh)==len(a['times'])
        x,L,ty=a['x'],float(a['L']),a['ty']
        vals={s:a[s] for s in ['centered','small','large'] if s in a}
        aux=dict(times=a['times'],tail=a['tail'],com=a['com'],K=a['K'])
        if g==1:aux['charge']=atgrid(T,len(a['grid']),int(a['indices'][-1]))
        else:aux['charge']=(0.,0.)
    return x,L,ty,hh,vals,aux
def tohomes(x,L,Y):
    tree=cKDTree(np.minimum(x%L,np.nextafter(L,0.)),boxsize=L)
    assert tree.query(x%L,k=2)[0][:,1].min()>.60
    dist,id1=tree.query(Y%L,distance_upper_bound=.30000000001)
    return np.where(dist<=.30,id1,-1).astype(np.int16)
def g4raw(ID):
    from g4_polish import target,checkq
    from glass_md import start
    x,ty,L,_=start('050',ID)
    with np.load(target(ID,-1),allow_pickle=False) as a:
        assert checkq(json.loads(str(a['diag'])))
        ix=a['y']
        assert np.array_equal(x,a['raw'])
    r={s:[] for s in ('raw','average','y')}
    for b in range(24):
        with np.load(target(ID,b),allow_pickle=False) as a:
            assert checkq(json.loads(str(a['diag'])))
            for s in r:r[s].append(a[s])
    hh={}
    for s,z in r.items():
        hh[s]=tohomes(ix if s=='y' else x,L,np.asarray(z))
    rng=np.random.default_rng([620432,50,ID,0])
    hh['iid']=tohomes(x,L,x[None]+.20*rng.normal(size=(24,len(x),3)))
    rng=np.random.default_rng([620432,50,ID,1])
    v=2*np.pi*np.roll(x,-1,axis=-1)/L
    w=.20*rng.normal(size=(24,2,1,3))
    hh['waves']=tohomes(x,L,x[None]+w[:,0]*np.cos(v)+w[:,1]*np.sin(v))
    return ix,x,L,ty,hh

def directstats(h,mu,X):
    R=h.sum(1);k=h.shape[1]
    r=R-R.mean()
    V=r@r
    amp=np.std(X)
    if amp<1e-9 or not V>0:return dict(sd_x=amp)
    a=X-X.mean()
    loss=(a@r)**2/(a@a)
    return dict(sd_x=amp,rho_x=(a@r)/np.sqrt((a@a)*V),residual=(V-loss)/(k*(len(R)-2)))
def perjob(g,T,k,r,s,c,b,red):
    # r fluctuation rows, s pair shells, c clock rows, b raw log arrays, red readout controls.
    if g==4:
        ix,x,L,ty,packs=g4raw(k)
        for mode,Z in packs.items():
            xx=ix if mode=='y' else x
            head=dict(g=g,T=T,id=k,sub=0,mode=mode,t=10.8,lag=0,endpoint=1)
            h,mu=mutual(Z)
            r.append(dict(**head,**moments(h,mu)))
            cs,ts=clockstats(xx,L,Z,h,mu,T,k,True)
            c.extend([dict(**head,**a) for a in cs])
            ev=fixedbets(xx,L,Z,h,mu,T,k,0)
            b.setdefault((0,mode),[]).append(dict(id=k,**ev,**ts,charge=(0.,0.)))
        return
    x,L,ty,H,variants,aux=ka(g,T,k)
    for sub in [0,1]:
        xx,hh=sample(x,ty,H,sub)
        head=dict(g=g,T=T,id=k,sub=sub,mode='raw')
        rows,sh,hmu=moments_all(xx,L,hh)
        s.extend([dict(**head,**a) for a in sh])
        for l,a in enumerate(rows):
            h,mu=hmu[l]
            dt=aux['times'][l];last=int(l==len(rows)-1)
            info=dict(**head,t=dt,endpoint=last)
            tails=np.mean(aux['tail'][l,sub],axis=1)
            a.update(tail1=tails[0],tail2=tails[1],tail4=tails[2],tail6=tails[3],MSD=tails[4])
            # Pointwise geometry with a 1e-8 margin for a floating point tie.
            for z,w in zip((2,4,6),tails[1:4]):assert a['B'+str(z)]<=w+1.e-8
            a['com_max']=aux['com'][l].max()
            a['k_sd']=aux['K'].std()
            r.append(dict(**info,**a))
            g3=(g==2 and T=='050' and last and sub==0)
            if last or (sub==0 and g in (1,2)):
                cs,ts=clockstats(xx,L,hh[l],h,mu,T,k,g3)
                c.extend([dict(**info,lag=l,**z) for z in cs])
                if last and ((g==1 and T=='044' and sub==0) or (g==2 and T=='050')):
                    ev=fixedbets(xx,L,hh[l],h,mu,T,k,sub,g3)
                    if g3:
                        _,F,_=edge_sums(xx,L,h,hh[l],mu)
                        assert abs(F[np.triu_indices(len(h),1)].mean()-a['G2'])<1.e-10
                    b.setdefault((sub,'raw'),[]).append(dict(id=k,charge=aux['charge'],**ev,**ts))
        h,mu=hmu[-1]
        for name,value in [('energy',aux['K']),('com',aux['com'][-1])]:
            red.append(dict(**head,control=name,**directstats(h,mu,value)))
        rng=np.random.default_rng([620430,int(T),k,g])
        hs=rng.permuted(h,axis=0)
        assert np.array_equal(h.sum(0),hs.sum(0))
        red.append(dict(**head,control='shuffle',chi=hs.sum(1).var(ddof=1)/hs.shape[1],
                        I=hs.var(0,ddof=1).mean()))
        for name,V in variants.items():
            _,Z=sample(x,ty,V,sub)
            h,mu=mutual(Z)
            v=moments(h,mu)
            red.append(dict(**head,control=name,**v))
            if g==2 and sub==0 and T=='050':
                info=dict(g=g,T=T,id=k,sub=sub,mode=name,t=aux['times'][-1],lag=len(H)-1,endpoint=1)
                cs,ts=clockstats(xx,L,Z,h,mu,T,k,False)
                c.extend([dict(**info,**a) for a in cs])
def bets(g,T,bb,tag):
    ev=[];details=[]
    for (sub,mode),b in bb.items():
        arr={s:np.stack([row[s] for row in b]) for s in b[0]}
        np.savez_compressed(out/f'{tag}_sub{sub}_{mode}.npz',**arr)
        penalty,flat=arr['charge'].sum(0)
        base=dict(g=g,T=T,sub=sub,mode=mode,starts=len(b))
        def entry(test,w,d=0):
            score=logmean(w)
            ev.append(dict(**base,test=test,d=d,logE=(score+penalty)/np.log(10),
                            flat=(score+flat)/np.log(10),uncharged=score/np.log(10),
                            cost=-penalty/np.log(10)))
        for test in ('fixed','far','order','rank'):
            if test not in arr:continue
            val=arr[test].sum(0)
            for ij,v in np.ndenumerate(val):
                details.append(dict(**base,test=test,axes='.'.join(str(x) for x in ij),log10=(float(v)+penalty)/np.log(10)))
            if test in ('fixed','far'):entry(test,val)
            else:
                pairs=[('order',val)] if test=='order' else [('rank1',val[0]),('rank2',val[1])]
                for name,z in pairs:
                    entry(name,z)
                    for d,u in zip(DSET,z):entry(name,u,d)
    if ev:
        table(out/f'{tag}_tests.csv',ev)
        table(out/f'{tag}_bets.csv',details)
def run(g,T):
    tag=f'G{g}_{T}';r=[];s=[];c=[];b={};red=[];t=time.monotonic()
    if g==4:
        from g4_fetch import g4ids
        ids=g4ids
    else:ids=cases(T,g) if g!=3 else [1,26]
    for j,k in enumerate(ids):
        perjob(g,T,k,r,s,c,b,red)
        if (j+1)%5==0 or j==len(ids)-1:print(tag,j+1,'of',len(ids),round(time.monotonic()-t,1),flush=True)
    for name,rows in [('stats',r),('shells',s),('cells',c),('controls',red)]:
        if rows:table(out/f'{tag}_{name}.csv',rows)
    bets(g,T,b,tag)
if __name__=='__main__':
    for a in sys.argv[1:]:
        g,t=a.split('_')
        run(int(g),t)

