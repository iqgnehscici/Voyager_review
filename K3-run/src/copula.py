"""Fit conditional length and direction dependence on particle pairs, never K3 targets."""
from train import *
import k3_tools as k
from scipy.spatial import cKDTree
from scipy.special import hyp2f1,gamma,gammainc,ndtri
from scipy.optimize import minimize
from scipy.stats import qmc
from waves import spectrum,design,fit_shells,sample_field
from pilot import csvout
from prepare import atomic
from hard import mic
RADII=[1.5,2.5,4.]
EDGES=np.array([0.,.95,1.05,1.20,1.50,1.90,2.40,3.,3.80,4.8])
def angle_mean(rho,d):
    c=2./d*(gamma((d+1)/2)/gamma(d/2))**2
    return c*rho*hyp2f1(.5,.5,1+d/2,rho*rho)
def angle_map(d):
    r=np.linspace(0,.97,20001)
    f=angle_mean(r,d)
    return r,f,np.gradient(f,r)
def distance_matrix(x,L,dev):
    z=torch.as_tensor(x%L,dtype=torch.float32,device=dev)
    dr=z[:,None,:]-z[None,:,:]
    dr-=L*torch.round(dr/L)
    return torch.linalg.vector_norm(dr,dim=-1)
def kernel(r,cut):
    w=(1-r/cut).clamp_min(0).square()
    return w/w.norm(dim=1,keepdim=True)
def site_bins(z,med,cells,sub=3):
    _,typeid=np.unique(z,return_inverse=True)
    groups=np.empty(len(z),dtype='i')
    slots=np.empty(len(z),dtype='i')
    for t in np.unique(typeid):
        ids=np.flatnonzero(typeid==t)
        groups[ids[np.argsort(med[ids],kind='stable')]]=t*sub+np.arange(len(ids))*sub//len(ids)
    for b in np.unique(cells):
        ids=np.flatnonzero(cells==b)
        slots[ids[np.argsort(med[ids],kind='stable')]]=np.arange(len(ids))
    assert len(set(zip(cells,slots)))==len(z)
    return groups,slots
@torch.no_grad()
def median(law):
    d=law['mu'].shape[-1]
    pts=qmc.Sobol(d+1,scramble=True,seed=231229).random_base2(8)
    seq=torch.as_tensor(ndtri(pts),dtype=law['A'].dtype,device=law['A'].device)
    n=len(law['A'])
    u=draw(law,seq[None,:,0].expand(n,-1),seq[None,:,1:].expand(n,-1,-1))
    return u.norm(dim=-1).median(dim=-1).values.cpu().numpy()
def sample_pairs(x,L,slots,tag):
    r=rng('pairs',*tag)
    tree=cKDTree(np.minimum(np.mod(x,L),np.nextafter(L,0)),boxsize=L)
    ij=tree.query_pairs(min(4.8,L/2),output_type='ndarray')
    rad=np.linalg.norm(mic(x[ij[:,0]]-x[ij[:,1]],L),axis=1)
    kk=np.searchsorted(EDGES,rad,side='right')-1
    pairs=[];bins=[]
    for b in range(len(EDGES)-1):
        w=np.flatnonzero(kk==b)
        if len(w):
            pick=r.choice(w,size=min(len(w),1536),replace=False)
            pairs.append(ij[pick]);bins.append(np.full(len(pick),b))
    # For S, all same-slot pairs are legitimate. Sample at most 15,000.
    i,j=np.nonzero(np.triu(slots[:,None]==slots[None,:],1))
    if len(i)>15000:
        take=r.choice(len(i),15000,replace=False);i=i[take];j=j[take]
    return np.concatenate(pairs).T,np.concatenate(bins),np.array([i,j])
def summary(grp,i,j,b,g,v,kernelvals):
    p,q=np.minimum(grp[i],grp[j]),np.maximum(grp[i],grp[j])
    # Within-start contrasts. These cross-products equal those of L-1 orthonormal
    # Helmert contrasts of L iid launches. Static calibration bias cannot masquerade
    # as stochastic coordination. The angular target similarly subtracts cross-launch alignment.
    l=g.shape[1]
    g=(g-g.mean(1,keepdims=True))*np.sqrt(l/(l-1))
    v=(v-v.mean(1,keepdims=True))*np.sqrt(l/(l-1))
    g1=g[i];g2=g[j]
    H=(g1*g1+g2*g2).mean(1)/2
    XY=(g1*g2).mean(1)
    COS=(v[i]*v[j]).sum(-1).mean(1)
    return np.stack([p,q,b,H,XY,COS,*kernelvals],axis=1).astype('f')
def compress(raw,j,m):
    # Fit a shared loading for each species and predicted-mobility tertile.
    # Kernel similarity rounding affects the training quadrature only.
    a=raw[:,:3].astype(np.int32)
    kc=np.rint(raw[:,6+j].clip(0.,1.)*2048).astype(np.int32)
    order=(a[:,2]*m+a[:,0])*m+a[:,1]
    combined=order.astype(np.int64)*2049+kc
    un,ids=np.unique(combined,return_inverse=True)
    sig=un//2049
    n=np.bincount(ids);v=np.stack([np.bincount(ids,weights=raw[:,k]) for k in (3,4,5)])
    return (sig//m%m,sig%m,sig, (un%2049)/2048., n, *v)
def objective(data,m,channel,dim):
    i,j,b,kc,n,H,X,Y=data
    den=n.sum()
    def grad(p,h):
        return np.bincount(i,weights=h*kc*p[j],minlength=m)+np.bincount(j,weights=h*kc*p[i],minlength=m)
    if channel=='len':
        def score(p):
            r=p[i]*p[j]*kc
            u=1-r*r
            # Average bivariate Gaussian negative log likelihood up to a constant.
            loss=(.5*n*np.log(u)+(H-r*X)/u).sum()/den
            h=((-n*r-X)/u+2*r*(H-r*X)/(u*u))/den
            return loss,grad(p,h)
    else:
        grid,values,slope=angle_map(dim)
        count=np.bincount(b,weights=n)
        def score(p):
            r=p[i]*p[j]*kc
            theory=np.interp(r,grid,values)
            residual=np.bincount(b,weights=n*theory-Y)/np.maximum(count,1.)
            loss=count@(residual**2)/den
            h=(2./den)*residual[b]*n*np.interp(r,grid,slope)
            return loss,grad(p,h)
    return score
def optimize(train_ids,val_ids,model,tag,aux,case):
    outdir=case/'within-pairdata';outdir.mkdir(parents=True,exist_ok=True)
    device=next(model.parameters()).device
    spectra=[];vs=[];cache={}
    for h,(role,num) in enumerate(train_ids+val_ids):
        p=outdir/f'{role}-{num}.npz'
        if not p.exists():
            x,z,L,u,t=load_data(tag,role,num);dim=x.shape[1]
            obs=example(x,z,L,u,device,aux)
            with torch.no_grad():
                law=model(obs)
                g,v,_=inverse(law,obs['u'])
                g,v=g.cpu().numpy(),v.cpu().numpy()
                med=median(law)
                c=k.cells_at(x,L,3 if dim==3 else 4)
                grp,slots=site_bins(z,med,c)
                local,bins,sparse=sample_pairs(x,L,slots,(tag,role,num))
                i,j=local
                r=distance_matrix(x,L,device)
                a,b=torch.as_tensor(i,device=device),torch.as_tensor(j,device=device)
                sims=[]
                for cut in RADII:
                    w=kernel(r,cut)
                    sims.append((w@w.T)[a,b].cpu().numpy())
                lv=summary(grp,i,j,bins,g,v,sims)
                i,j=sparse
                sv=summary(grp,i,j,np.zeros(len(i)),g,v,[np.ones(len(i))])
                des=design(x,L)
                spec=spectrum(u,des)
                var=u.var(axis=0,ddof=1).sum(1).mean()
                atomic(p,local=lv,slots=sv,spectra=spec,variance=var,shells=des[0],dim=dim,n=len(z),m=int(grp.max()+1))
        with np.load(p)as f:
            if h<len(train_ids):
                spectra.append(f['spectra']);vs.append(float(f['variance']))
            dim,n,m=int(f['dim']),int(f['n']),int(f['m']);shells=f['shells']
        if h%20==0:print(now(),tag,'particle summaries',h,role,num,flush=True)
    results={}
    spec=np.mean(spectra,axis=0)
    powers=fit_shells(spec,np.mean(vs),n,dim,shells)
    results['waves']=dict(shells=shells.tolist(),spec=spec.tolist(),private=float(np.mean(vs)),powers=powers.tolist())
    for label,fam,cuts in [('S','slots',[0.]),('L','local',RADII)]:
        def stack(ids):
            return np.concatenate([np.load(outdir/f'{role}-{i}.npz')[fam]for role,i in ids])
        train,val=stack(train_ids),stack(val_ids)
        results[label]={}
        for channel in ['len','dir']:
            fits=[]
            for j,r in enumerate(cuts):
                loss=objective(compress(train,j,m),m,channel,dim)
                check=objective(compress(val,j,m),m,channel,dim)
                sol=minimize(loss,np.full(m,.44),jac=True,bounds=[(0.,.98)]*m,method='L-BFGS-B',options={'ftol':1.e-13,'gtol':1.e-8,'maxiter':150})
                assert np.isfinite(sol.fun)
                fits.append(dict(cut=r,amp=sol.x.tolist(),train=float(sol.fun),validation=float(check(sol.x)[0]),independent=float(check(np.zeros(m))[0]),converged=bool(sol.success),status=str(sol.message)))
            choice=min(fits,key=lambda a:a['validation'])
            results[label][channel]=dict(choice=choice,fits=fits)
            print(now(),label,channel,'R',choice['cut'],'amp',np.round(choice['amp'],3),'loss',choice['validation'],'vs',choice['independent'],flush=True)
        del train,val
    asjson(case/'dependence.json',results)
    return results
def mixture(w,groups,slots,amp,l,dim,gen,device):
    shape=(len(groups),l*dim)
    a=torch.as_tensor(np.asarray(amp)[groups,None],device=device,dtype=torch.float32)
    v=torch.randn(shape,device=device,generator=gen)
    if w is None:
        shared=torch.randn((int(slots.max())+1,shape[1]),device=device,generator=gen)[torch.as_tensor(slots,device=device,dtype=torch.long)]
    else:shared=w@torch.randn(shape,device=device,generator=gen)
    return ((1-a*a).sqrt()*v+a*shared).reshape(len(groups),l,dim)
def generator(tag,role,i,label,device):
    return torch.Generator(device=device).manual_seed(seed('generator',tag,role,i,label)%2**63)
@torch.no_grad()
def stochastic(law,fit,x,z,L,c,tag,role,i,draws=256):
    """Yield vector panels using the exact same T_i and different Gaussian dependences."""
    device=law['A'].device;n,d=x.shape
    groups,slots=site_bins(z,median(law),c)
    r=distance_matrix(x,L,device)
    def emit(g,v):
        u=draw(law,g,v)
        return u.transpose(0,1).contiguous().cpu().numpy().astype(float)
    gen=generator(tag,role,i,'P',device)
    priv=emit(torch.randn((n,draws),generator=gen,device=device),torch.randn((n,draws,d),generator=gen,device=device))
    yield 'P',priv
    for label in ('S','L'):
        vec=[]
        for name,dim in [('len',1),('dir',d)]:
            cfg=fit[label][name]['choice']
            w=None if label=='S' else kernel(r,cfg['cut'])
            a=mixture(w,groups,slots,cfg['amp'],draws,dim,generator(tag,role,i,label+name,device),device)
            vec.append(a)
        yield label,emit(vec[0].squeeze(-1),vec[1])
        if label=='L':
            q=vec[1].square().sum(-1).cpu().numpy().astype(float)
            g=ndtri(np.clip(gammainc(.5*d,.5*q),1.e-12,1-1.e-12))
            yield 'vector',emit(torch.as_tensor(g,device=device,dtype=torch.float32),vec[1])
    des=design(x,L)
    a=fit['waves']
    assert np.array_equal(des[0],a['shells'])
    mu=(law['mu'][:,None,:]@law['frame'].transpose(1,2)).squeeze(1).cpu().numpy()
    # A separate independent reference sample estimates local second moments.
    gen=generator(tag,role,i,'wave-moment',device)
    sample=emit(torch.randn((n,256),generator=gen,device=device),torch.randn((n,256,d),generator=gen,device=device))
    var=np.square(sample-mu).sum(2).mean(0)
    for cut in (2,4):
        gen=generator(tag,role,i,'Eprivate'+str(cut),device)
        base=emit(torch.randn((n,draws),generator=gen,device=device),torch.randn((n,draws,d),generator=gen,device=device))
        powers=np.array(a['powers'])*(des[0]<=cut**2)[:,None]
        field=sample_field(des,powers,draws,('trained-wave',tag,role,i,cut))
        factor=np.sqrt(np.clip(1-powers.sum()/np.maximum(var,1.e-12),0.,1.))
        yield 'E'+str(cut),mu[None]+(base-mu[None])*factor[None,:,None]+field

def test():
    # Angular integral by a direct probability experiment.
    rs=rng('angular')
    for d in (2,3):
        for rho in (.1,.5,.95):
            a=rs.normal(size=(250000,d));b=rho*a+np.sqrt(1-rho**2)*rs.normal(size=a.shape)
            q=((a*b).sum(1)/(np.linalg.norm(a,axis=1)*np.linalg.norm(b,axis=1))).mean()
            print('direction',d,rho,q,angle_mean(rho,d))
            assert abs(q-angle_mean(rho,d))<.005
    v=rs.normal(size=(28,20,3));v/=np.linalg.norm(v,axis=2,keepdims=True)
    i,j=np.triu_indices(28,1);gp=np.arange(28)%3
    raw=summary(gp,i,j,gp[i],rs.normal(size=(28,20)),v,[rs.uniform(size=len(i))])
    dat=compress(raw,0,3)
    from scipy.optimize import check_grad
    for ch in ('len','dir'):
        obj=objective(dat,3,ch,3)
        err=check_grad(lambda p:obj(p)[0],lambda p:obj(p)[1],np.array([.3,.6,.9]),epsilon=1e-6)
        print('gradient',ch,err);assert err<1e-5
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    else:
        path=Path('models')/sys.argv[1]
        a,model=fitted(path)
        optimize(a['train'],a['val'],model,a['tag'],a['auxiliary'],path)
