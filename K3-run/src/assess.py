"""One-pass observational and generator estimates. Save all paired summaries and diagnostic sufficient statistics."""
from copula import *
from measure import scorevec,relative,private,separate,average_graph,grouped,summarize,pair_stats
from pilot import write_json
from waves import design,spectrum
from scipy.spatial.distance import pdist
import itertools
def split_stats(length,z,rep=32):
    """Species-centered site propensity reliability on disjoint launch halves."""
    l=len(length)
    rnd=rng('split-half',l)
    ix=np.stack([rnd.permutation(l) for _ in range(rep)])
    select=np.zeros((rep,l))
    select[np.arange(rep)[:,None],ix[:,:l//2]]=2/l
    first=select@length;second=2*length.mean(0)-first
    def summ(t):
        a=first[:,z==t];a-=a.mean(1,keepdims=True)
        b=second[:,z==t];b-=b.mean(1,keepdims=True)
        return np.array([(a*a).sum(1),(b*b).sum(1),(a*b).sum(1)])
    return np.array([summ(t) for t in np.unique(z)])
def covars(a,b,z):
    def summ(t):
        x=a[z==t];x=x-x.mean()
        y=b[z==t];y=y-y.mean()
        return [(x*x).sum(),(y*y).sum(),(x*y).sum()]
    return np.array([summ(t)for t in np.unique(z)])
def prop_check(v,u,z):
    return covars(np.linalg.norm(v,axis=-1).mean(0),np.linalg.norm(u,axis=-1).mean(0),z)
def uid(role,i):return role+'-%04d'%i
def weights(s,ell):
    """Exact paired W of the matched-size retrieval panel."""
    if len(s['maps'])>1:
        y=sum(s['maps'].values())[:ell]
        return float(pdist(y,'sqeuclidean').mean())
    return 0.
def turnover(x,z,L,u,packs,scores):
    """Secondary measured association. No interpretation as an admissible hard-sphere trajectory."""
    nn=12 if x.shape[-1]==3 else 6
    def contacts(x):
        y=np.minimum(np.mod(x,L),np.nextafter(L,0.))
        d,i=cKDTree(y,boxsize=L).query(y,k=nn+1)
        return i[:,1:],d[:,1]
    start,_=contacts(x)
    churn=[];overlaps=[];bad=[];pairs=[]
    for v in u:
        ids,dist=contacts(x+v)
        value=1-(ids[:,:,None]==start[:,None,:]).any(2).mean(1)
        churn.append(value[packs].mean(1))
        if x.shape[1]==3:
            overlaps.append((dist<1-.075*(z+z[ids[:,0]])-1.e-6).mean())
            p=np.minimum(np.mod(x+v,L),np.nextafter(L,0.))
            i,j=cKDTree(p,boxsize=L).query_pairs(1.,output_type='ndarray').T
            dr=p[i]-p[j];dr-=L*np.rint(dr/L)
            mask=np.linalg.norm(dr,axis=1)<1.-.075*(z[i]+z[j])-1.e-6
            bad.append(np.unique(np.r_[i[mask],j[mask]]).size/len(z))
            pairs.append(mask.sum()/len(z))
            assert bad[-1]+1.e-12>=overlaps[-1]
    churn=np.asarray(churn)
    a=scores-scores.mean(0);b=churn-churn.mean(0)
    denom=float(np.linalg.norm(a)*np.linalg.norm(b))
    return dict(turnover=float(churn.mean()),association=float(np.sum(a*b)/denom) if denom else None,
                nearest_overlap=float(np.mean(overlaps)) if overlaps else None,
                any_overlap=float(np.mean(bad)) if bad else None,pairs_per_site=float(np.mean(pairs)) if pairs else None)
def measure_panel(label,u,x,z,L,G,c,c2,geo,g2,rows,buf,ell,gt=None,des=None,kin=False):
    synthetic=label not in ('MD','private','unpaired','alternate')
    assert u.shape[1:]==x.shape and np.isfinite(u).all()
    complete=label not in ('unpaired',)
    for view,graph,cell,geometry in [('raw',None,c,geo),('cage',G,c,geo),('transfer',None,c2,g2)]:
        if cell is None or (not complete and view!='cage') or (view=='transfer' and label not in ['MD','L','S','P','vector']):continue
        s=scorevec(u,z,cell,graph,wantq=view!='transfer',disjoint=synthetic,geo=geometry)
        row,hit=summarize(s,ell)
        if hit is not None:
            buf[label+'_'+view+'_hits']=hit
            row['panel_W']=weights(s,ell)
            row['frac_panel']=row['loss']/row['panel_W'] if row['panel_W'] else None
        rows.append(dict(arm=label,view=view,**row))
        for key in ('W','D','Q'):
            if key in s:buf[label+'_'+view+'_'+key]=s[key]
    if complete:
        s,packs,y=grouped(x,u,L,c,disjoint=synthetic)
        for key in ('W','D','Q'):buf[label+'_group_'+key]=s[key]
        row=summarize(s)[0]
        row['ngroups']=len(packs)
        phi=k.basis(x,L)[packs]
        sv=np.linalg.svd(phi,compute_uv=False)
        row['condition']=float((sv[:,0]/sv[:,-1]).max())
        row['min_sigma']=float(sv[:,-1].min())
        if kin:row.update(turnover(x,z,L,u[:ell],packs,y[:ell]))
        rows.append(dict(arm=label,view='group',**row))
    if des is not None:
        buf[label+'_spec']=spectrum(u,des)
        length=np.linalg.norm(u,axis=-1)
        buf[label+'_length']=length.astype('f')
        if label=='MD':buf['split']=split_stats(length,z)
        if gt is not None:buf[label+'_prop']=prop_check(u,gt,z)
def raw_only(tag,role,num,out,with_alt=False,transfer=False,kin=False):
    """Measure a development panel independently from any fit."""
    name=out/uid(role,num)
    if name.with_suffix('.json').exists():return
    x,z,L,u,lag=collect(float(tag[2:])/100,role,num,24)
    G=average_graph(x,L,nn=12)
    c=k.cells_at(x,L,3);c2=k.cells_at(x,L,4) if transfer else None
    g=k.geometry(z,c);g2=k.geometry(z,c2) if transfer else None
    buf=dict(z=z,lag=lag);rows=[]
    def run(label,v):
        measure_panel(label,v,x,z,L,G,c,c2,g,g2,rows,buf,len(u),kin=kin)
    run('MD',u)
    run('private',private(u,tag,role,num,'private'))
    run('unpaired',separate(u,z,tag,role,num,'unpaired'))
    if with_alt:
        alt=collect(float(tag[2:])/100,role,num,24,True)
        run('alternate',alt[3])
    buf['overlap']=(np.linalg.norm(u,axis=-1)<=.30).mean()
    atomic(name.with_suffix('.npz'),**buf)
    write_json(name.with_suffix('.json'),dict(role=role,id=num,lag=lag,rows=rows))
@torch.no_grad()
def experiment_panel(info,net,fit,role,num,out,transfer=False,draws=256,kin=False):
    name=out/uid(role,num)
    if name.with_suffix('.json').exists():
        j=json.loads(name.with_suffix('.json').read_text())
        assert j['sha']==info['sha256'] and j['draws']==draws
        return
    tag=info['tag']
    x,z,L,u,lag=load_data(tag,role,num)
    device=next(net.parameters()).device
    d=x.shape[1]
    G=average_graph(x,L,nn=12 if d==3 else 6)
    c=k.cells_at(x,L,3 if d==3 else 4)
    c2=k.cells_at(x,L,4 if d==3 else 6) if transfer else None
    g=k.geometry(z,c);g2=k.geometry(z,c2) if transfer else None
    law=net(example(x,z,L,None,device,info['auxiliary']))
    des=design(x,L)
    buf=dict(z=z,lag=lag,overlap=(np.linalg.norm(u,axis=-1)<=.30).mean(),shells=des[0])
    rows=[]
    def run(label,v):
        kin_arm=kin and label in ('MD','E2','E4','P','L')
        with_spec=label not in ('private','unpaired')
        measure_panel(label,v,x,z,L,G,c,c2,g,g2,rows,buf,len(u),gt=u if with_spec else None,des=des if with_spec else None,kin=kin_arm)
    run('MD',u)
    run('private',private(u,tag,role,num,'private'))
    run('unpaired',separate(u,z,tag,role,num,'unpaired'))
    for label,v in stochastic(law,fit,x,z,L,c,tag,role,num,draws):
        run(label,v)
    atomic(name.with_suffix('.npz'),**buf)
    write_json(name.with_suffix('.json'),dict(sha=info['sha256'],role=role,id=num,lag=lag,rows=rows,draws=draws))
def evaluate_run(case,cohort,end,draws):
    case=Path('models')/case
    info,model=fitted(case)
    tag=info['tag'];fit=json.loads((case/'dependence.json').read_text())
    if cohort=='val':ls=info['val']
    elif cohort=='test':
        if tag.startswith('HS'):
            freeze=json.loads(Path('locks/confirmatory.json').read_text())
            assert end==freeze[tag]['n'] and info['sha256']==freeze[tag]['model_sha']
            assert digest(case/'dependence.json')==freeze[tag]['dependence_sha']
        ls=roster(tag,'test',end)
        assert not set(map(tuple,info['train']+info['val'])).intersection(ls)
    else:raise ValueError('cohort')
    out=Path('results')/case.name/(cohort if draws==256 else cohort+str(draws))
    out.mkdir(exist_ok=True,parents=True)
    tic=time.time()
    for j,(role,num) in enumerate(ls):
        # The untrained grid can be used for estimating design power after model selection is complete.
        transfer=cohort=='test' or (case.name in ('HS55','HS58') and (case/'choice.json').exists())
        experiment_panel(info,model,fit,role,num,out,transfer=transfer,draws=draws,kin=cohort=='test')
        if j%5==0 or j+1==len(ls):print(now(),case,cohort,j+1,len(ls),'seconds',round(time.time()-tic,2),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='raw':
        tag,role,num,count=sys.argv[2:6]
        out=Path('results')/tag/('pilot' if role=='dev' else 'numerics')
        out.mkdir(parents=True,exist_ok=True)
        for i in range(int(num),int(num)+int(count)):
            raw_only(tag,role,i,out,with_alt=role=='val',kin=True)
    else:
        evaluate_run(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else None,int(sys.argv[4]) if len(sys.argv)>4 else 256)
