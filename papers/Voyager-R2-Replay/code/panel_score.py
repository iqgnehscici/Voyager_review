"""Reproduce the T50 panel experiment after testing the kernel. No G7/G8 reads."""
from aperture import DIR,QSET,M,np,F,I2,I4,dll,geom,groups,theory,write
import math,json,sys,time
def synth(idx,rare):
    sizes=[[64]*64,[96]*32+[32]*32,[3072]+[32]*32][idx]
    n=sum(sizes);assert n==4096
    H,h,_=geom(sizes)
    level=1 if rare else 2/float(H)
    rng=np.random.default_rng([621501,idx,rare])
    cell=I2(np.repeat(np.arange(len(sizes)),sizes))
    gr=I4(np.repeat(groups(sizes),sizes))
    R=np.empty((8192,n),dtype=np.int16)
    active=0
    for u in range(0,len(R),64):
        flags=rng.random((64,1)) < (1/float(H) if rare else 1.)
        active+=int(flags.sum())
        signs=rng.integers(2,size=(64,max(gr)+1))*2-1
        bias=flags*np.sqrt(level)*signs[:,gr]*(gr>=0)
        raw=(rng.random((64,n)) < (1+bias)*.5).astype(float)+rng.random((64,n))*.25
        order=raw.argsort(1)
        assert np.all(np.diff(np.take_along_axis(raw,order,axis=1),axis=1)>0)
        R[u:u+64]=order.argsort(1)+1
    w0,slope=theory(sizes)
    target=w0+slope*(1 if rare else 2)/H
    return [(idx,cell,R,I4(np.arange(len(R)).reshape(-1,2)))],float(target),active
def glass(t):
    from rank_analysis import read,grid
    ids,z,c,R,_,_,_=read(t)
    rows=[];n=3277
    for i,k in enumerate(ids):
        mask=z[i]==0
        cc=I2(grid(c[i],4)[mask])
        a=I2(R[i][:,mask])
        assert a.shape==(24,n)
        p=I4(np.column_stack(np.triu_indices(24,1)))
        rows.append((int(k),cc,a,p))
    return rows,None,None
def get(groups,task):
    W=[];meta=[]
    for k,c,R,p in groups:
        n=len(c);d=int(c.max())+1
        h=list(map(int,np.bincount(c,minlength=d)))
        assert min(h)>0 and d<=64 and len(h)==d
        H,z,_=geom(h)
        assert np.all(np.sort(R,axis=1)==np.arange(1,n+1))
        s=np.array([np.bincount(c,weights=r,minlength=d) for r in R]).astype(np.int64)
        diff=(s[p[:,0]]-s[p[:,1]])/float(n)
        assert np.max(np.abs(diff.sum(1)))<1e-9
        w=(diff**2).sum(1)/n
        local=float(np.mean((diff*diff*d/n)**2))
        theta=np.array(h,dtype=float)*(1-np.array(h)/n);pi=theta**2/sum(theta**2)
        exact2=float(np.mean((diff**4/pi).sum(1)/n**2))
        assert np.mean(w**2)<=exact2+1.e-8 and exact2<=float(z)*w.mean()+1e-8
        meta.append(dict(task=task,id=k,N=n,d=d,nmin=min(h),nmax=max(h),H=float(H),h=float(z),
            w=float(w.mean()),var=float(w.var()),scaled_local4=local,intrinsic2=exact2))
        W.extend(w)
    return np.array(W),meta
def source(groups,q,task,design):
    v=[]
    for k,c,R,p in groups:
        n=len(c);d=int(c.max())+1
        x=np.empty((len(p),M),float)
        dll.panels(n,d,q,c,R,p,len(p),M,int(task),int(k),int(design),x)
        assert np.isfinite(x).all()
        v.append(x)
    return np.vstack(v)
def ratio(x,y):
    a,b=x.mean(),y.mean()
    h=a/b
    se=(x/a-y/b).std(ddof=1)/np.sqrt(len(x))
    return h,h*np.exp(-1.96*se),h*np.exp(1.96*se),se
def main():
    s=time.monotonic()
    tst=json.loads((DIR/'checks.json').read_text())
    assert tst['checked']==128
    details=[];scores=[];population=[];batches=[]
    for task,name in enumerate(['balanced','balanced_rare','uneven','uneven_rare','giant','giant_rare','G6_04685','G6_056']):
        if task>=6:
            groups,target,active=glass(name[3:])
        else:groups,target,active=synth(task//2,task%2)
        W,meta=get(groups,name)
        details.extend(meta)
        n=len(groups[0][1]);d=int(groups[0][1].max())+1
        summary=dict(task=name,N=n,d=d,paired=len(W),H=np.mean([u['H'] for u in meta]),h=np.mean([u['h'] for u in meta]),
             exact=target,events=active,w=W.mean(),sd=W.std(),se=W.std(ddof=1)/np.sqrt(len(W)) if task<6 else None,
             fourth=np.mean([u['scaled_local4'] for u in meta]),intrinsic2=np.mean([u['intrinsic2'] for u in meta]))
        population.append(summary)
        print(name,'mean',W.mean(),'expected',target,'elapsed',round(time.monotonic()-s,1),'s',flush=True)
        for q in QSET:
            arr=[];v=dict(task=name,q=q,mc_reps=M*len(W),full_mean=W.mean(),full_var=W.var())
            for design,lab in enumerate(['U','A']):
                ans=source(groups,q,task,design)
                assert ans.shape==(len(W),M)
                rel=ans-W[:,None]
                av=rel.mean(0)
                mse=(rel**2).mean(0)
                total=((ans-W.mean())**2).mean(0)
                arr.append([mse,total])
                for k in range(M):
                    batches.append(dict(task=name,q=q,design=lab,batch=k,offset=av[k],mask=mse[k],total=total[k]))
                v.update({lab+"_mse":mse.mean(),lab+"_risk":total.mean(),lab+"_bias":av.mean(),lab+"_se":av.std(ddof=1)/8,
                          lab+"_neg":(ans<0).mean()})
            for k,tag in enumerate(['mask','total']):
                h,a,b,se=ratio(arr[0][k],arr[1][k])
                v.update({tag+'_ratio':h,tag+'_lo':a,tag+'_hi':b,tag+'_se_log':se})
            v['status']=''
            if task>=6 and q==8:
                v['status']='cleared' if v['mask_lo']>4 else 'miss' if v['mask_hi']<=4 else 'unresolved'
            scores.append(v)
            print(name,q,'gain',round(v['mask_ratio'],3),round(v['total_ratio'],3),v['status'],flush=True)
        del groups
    write("batches.csv",batches);write("population.csv",population)
    write("starts.csv",details);write("risk.csv",scores)
    print('all',len(scores),len(batches),round(time.monotonic()-s,2),flush=True)
if __name__=='__main__':main()
