"""Alternative numerical reading of stored arrays and primary masks.
This is a check by a second implementation by the same team, not a fresh cohort.
No score retuning. Run after the primary summary.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.spatial.distance import pdist,squareform
import json,itertools
from glass_analyze import ka,g4raw
from glass_inputs import cases
from g4_fetch import g4ids
from glass_summary import out,root,read
ll=np.asarray([.25,.5,.9,1.],np.longdouble)
errs={}
def compare(tag,a,b,tol=1.e-7):
    a=np.asarray(a,float);b=np.asarray(b,float)
    assert a.shape==b.shape,(tag,a.shape,b.shape)
    assert np.isfinite(a).all() and np.isfinite(b).all(),tag
    err=float(abs(a-b).max())
    errs[tag]=max(errs.get(tag,0.),err)
    assert err<tol,(tag,err,tol)
def mult(x):
    return np.log(np.prod(1+np.asarray(x,np.longdouble)[...,None]*ll,axis=-2).mean(0))
def longlog(a):
    a=np.asarray(a,np.longdouble)
    return np.log10(np.exp(a-a.max()).mean())+a.max()/np.log(np.longdouble(10))
def orderdiff(v):
    return (np.square(v).sum(-1)-abs((abs(v)*v).sum(-1)))/2
def direct(g,T,i,k,x,L,Z,arr,tag,colors=None,Mdata=None,far=False):
    m,N=Z.shape
    def pairs(code,h,sub):
        rng=np.random.default_rng([code,int(T),k,sub])
        it=1 if h==m else 32
        bags=[np.arange(m) if h==m else rng.permutation(np.arange(m)) for _ in range(it)]
        return np.stack(bags).reshape(it,-1,h)
    si=1 if '_sub1_' in tag else 0
    P=pairs(620427,2,si)
    a,b=P[:,:,0],P[:,:,1]
    H=Z==np.arange(N)
    mu=np.zeros((m,N),bool)
    for l,z in enumerate(Z):
        pairs1={tuple(sorted((i,int(j)))) for i,j in enumerate(z) if j>=0 and i!=j and z[j]==i}
        for edge in pairs1:mu[l,list(edge)]=True
    R=H.sum(1)
    denom=H[a]!=H[b]
    if i==0:
        w=read(root/f'KA/G{g}_{T}_stats.csv')
        line=w[(w['id']==k)&(w['sub']==si)&(w['mode']==tag.split('_')[-1])&(w.endpoint==1)].iloc[0]
        compare('R moments',[R.mean()/N,R.var(ddof=1)/N,H.var(0,ddof=1).mean(),mu.mean()],line[['Q','chi','I','B']].to_numpy(float))
    def boxes(d):
        xyz=np.floor((x/L%1)*d).astype(int)%d
        coord=(xyz[:,2]*d+xyz[:,0])*d+xyz[:,1]
        return np.unique(coord,return_inverse=True)[1].ravel()
    def yagg(h,region):
        return np.stack([h[:,region==t].sum(1) for t in np.unique(region)],axis=-1)
    for j,d in enumerate([1,2,4]):
        bins=boxes(d);y=yagg(H,bins)
        within=((bins[Z]==bins)&mu).sum(1)
        f=((y[a]-y[b])**2).sum(-1)-denom.sum(-1)-within[a]-within[b]
        compare('fixed kernels',mult(f/(2*N)),arr['fixed'][i,j])
    # Independent direct bin minimization, without logs inside the product.
    if i==0 or g==2:
        q=np.arange(8192,dtype=float)[:,None]/8192
        nearest=np.clip(R[None,:]/N,q,q+1./8192.)
        l=N*(R[None,:]/N-nearest)**2+q*q-(R+mu.sum(1))/N
        val=[np.log(np.prod(1+w*l.astype(np.longdouble),axis=1).min()) for w in ll]
        compare('bins',val,arr['fixed'][i,3])
    if far:
        # Explicit near rows at one start using a periodic cell enumeration with scipy.
        from scipy.spatial import cKDTree
        A=cKDTree(x%L,boxsize=L).query_ball_tree(cKDTree(x%L,boxsize=L),np.nextafter(2.,0.))
        inc=np.zeros((N,N),bool)
        for r,row in enumerate(A):inc[r,row]=1
        s=H.astype(np.int32)
        dif=s[a]-s[b]
        from scipy.sparse import csr_matrix
        G=csr_matrix(inc)@s.T
        cf=(mu & (~inc[np.arange(N),Z])).sum(1)
        score=(dif.sum(-1)**2-(dif*(G.T[a]-G.T[b])).sum(-1)-cf[a]-cf[b])/(2*N+inc.sum())
        compare('far',mult(score),arr['far'][i,0])
        scores=[]
        rng=np.random.default_rng([620428,int(T),k,0])
        for t in range(16):
            group=set();blocked=set()
            for j in rng.permutation(N):
                if j not in blocked:
                    group.add(j);blocked.update(A[j])
            used=np.isin(np.arange(N),list(group))
            z=H[:,used].sum(1)
            cf=(mu&used&used[Z]).sum(-1)
            sc=((z[a]-z[b])**2-denom[:,:,used].sum(-1)-cf[a]-cf[b])/(2*len(group))
            scores.append(np.exp(mult(sc)))
        compare('pack',np.log(np.mean(scores,0)),arr['far'][i,1])
    if 'order' not in arr:return
    P=pairs(620431,2,2)
    a,b=P[:,:,0],P[:,:,1]
    s=(H[a]!=H[b]).sum(-1)
    budget=s+mu.sum(-1)[a]+mu.sum(-1)[b]
    for j,d in enumerate([2,4,8]):
        bins=boxes(d);y=yagg(H,bins)
        D=orderdiff(y[a]-y[b])
        compare('order',mult((D-budget)/(2*N)),arr['order'][i,j])
        if Mdata is not None:
            compare('cap full',np.array([D/N,s/N]),Mdata[0,j])
        if g==2 and i in [0,7,15]:
            cm=((bins[Z]==bins)&mu).sum(1)
            for jj,mm in enumerate([6,12,24]):
                P0=pairs(620431,mm,mm)
                noise=(H[P0].var(axis=-2,ddof=1).sum(-1)+cm[P0].mean(-1))
                w=y[P0];w=w-w.mean(-2,keepdims=True)
                sv=np.linalg.svd(w,compute_uv=False)
                for r in [1,2]:
                    v=(np.square(sv[...,r:]).sum(-1)/(mm-1)-noise)/N
                    compare("rank_svd",mult(v*((mm-1)/mm)),arr['rank'][i,r-1,j,jj])
        if colors is None:continue
        for q in (2,3):
            rng=np.random.default_rng([620440,g,q,k,0])
            cc=rng.integers(0,q,(m,N))
            phases=np.array([1,-1],complex) if q==2 else np.array([1,-.5+1j*np.sqrt(.75),-.5-1j*np.sqrt(.75)])
            ys=[];tot=0
            for l,z in enumerate(Z):
                ok=z>=0
                val=phases[cc[l,z[ok]]]*phases[cc[l,ok]].conj()
                a0=np.zeros(bins.max()+1,complex)
                np.add.at(a0,bins[z[ok]],val)
                ys.append(a0)
            ys=np.asarray(ys)
            v=np.round(2*ys.real)/2
            j2=np.round(np.sum(ys.imag**2,axis=1)*4)/4
            total=(Z>=0).sum(-1)
            D=orderdiff(v[a]-v[b]);V=v.sum(1)
            for jj,alpha in enumerate(np.linspace(0,1,5)):
                if q==2:B=3*total-(2+2*alpha)*V+alpha**2*N;t=5+2*alpha+alpha**2
                else:B=2*total-(1+2*alpha)*V-3*j2+alpha**2*N;t=2.5+alpha+alpha**2
                compare('paint'+str(q),mult((D-B[a]-B[b])/(2*N*t)),colors[q][i,0,j,jj])
            if q==3:
                L1=total-V-j2
                compare('cap paint',np.stack([D/N,(L1[a]+L1[b])/N]),Mdata[1,j])
def verify():
    decisions=pd.read_csv(out/'decisions.csv')
    done=set()
    def cmp(g,name,l):
        row=decisions[(decisions.g==g)&(decisions.claim==name)]
        assert len(row)==1,(g,name)
        compare('log combined',l,row.log10_e.iloc[0])
        done.add((g,name))
    for g,T,mode,sub in [(2,'050','raw',0),(2,'050','raw',1),(4,'050','raw',0),(4,'050','y',0),(1,'044','raw',0)]:
        tag=f'G{g}_{T}_sub{sub}_{mode}'
        suffix='_'+mode+('_A' if sub else '_all')
        with np.load(root/f'KA/{tag}.npz') as z:arr=dict(z)
        ids=(cases(T,g) if g!=4 else g4ids)
        assert np.array_equal(ids,arr['id'])
        s=arr['charge'][:,0].sum()
        for t in ['fixed','far','order','rank']:
            if t not in arr or (t=='rank' and g!=2):continue
            vals=arr[t].astype(np.longdouble).sum(0)+s
            if t=='rank':
                for j in range(2):cmp(g,'rank'+str(j+1)+suffix,longlog(vals[j]))
            else:cmp(g,t+suffix,longlog(vals))
        cols=None;md=[None]*len(ids)
        if (g in [2,4] and sub==0 and mode=='raw'):
            cols={}
            for q in [2,3]:
                with np.load(root/f'colors/G{g}_raw_q{q}.npz') as z:cols[q]=z['logs']
                cmp(g,'ordered_'+str(q)+'_colors',longlog(cols[q][:,0].astype(np.longdouble).sum(0)))
            with np.load(root/f'depth/G{g}_stat.npz') as z:md=z['obs']
            for j,kind in enumerate(['full','paint']):
                d=md[:,j,:,0];b=md[:,j,:,1]
                def calc(m):
                    X=(d/m-b) if not j else (d-b-m*.5)/(3.+m*.5)
                    prod=np.ones((3,4),np.longdouble)
                    for xi in X:prod*=np.exp(mult(xi.swapaxes(0,1)))
                    return np.log10(prod.mean())
                cmp(g,'m1_'+kind,calc(1))
                L=read(root/f'depth/G{g}_limits.csv')
                for a0 in L[L.kind==kind].itertuples():
                    if a0.lower==1:assert calc(1)<np.log10(a0.target)
                    else:assert calc(a0.lower-2.e-7)>np.log10(a0.target)>calc(a0.lower+2.e-7)
        print('auditing',tag,flush=True)
        for i,k in enumerate(ids):
            if g==4:
                ix,x,L,_,dct=g4raw(k)
                if mode=='y':x=ix
                Z=dct[mode]
            else:
                x,L,ty,H,_,a=ka(g,T,k)
                Z=H[-1]
                if g==1:
                    nt=len(np.load(Path(f'data/hits/G1_T{T}_{k}.npz'))['grid'])
                    ii=int(np.load(Path(f'data/hits/G1_T{T}_{k}.npz'))['indices'][-1])
                    p=np.exp(-((np.arange(nt)-139)/4)**2/2)
                    compare('archive penalty',float(np.log(.95*p[ii]/p.sum()+.05/nt)),arr['charge'][i,0])
                if sub:
                    A=np.where(ty==0)[0]
                    U=np.full(len(ty)+1,-1,int);U[A]=np.arange(len(A))
                    Z=U[Z[:,A]];x=x[A]
            direct(g,T,i,k,x,L,Z,arr,tag,cols,md[i],g==2 and sub==0 and i==0)
    assert len(done)==19
    print(errs)
    Path('checks/evidence.json').write_text(json.dumps(dict(primary=len(done),errors=errs),indent=2)+'\n')
if __name__=='__main__':verify()

