"""Two- and three-color reductions. After compression only cyclic counts enter the
orthant test. The paired protocol is a separate full color-by-color table."""
import numpy as np,sys,time,math,json
from itertools import product,permutations
from pathlib import Path
from scipy.linalg import expm
from clock_statistics import clockmatch,grid,logmean,DSET,LAM
from glass_analyze import table,ka,g4raw
from glass_inputs import cases
from g4_fetch import g4ids
out=Path('results/colors');out.mkdir(exist_ok=True)
AL=np.array([0.,.25,.5,.75,1.])
C=np.array([[np.sqrt(2.),0.],[-1/np.sqrt(2.),np.sqrt(1.5)],[-1/np.sqrt(2.),-np.sqrt(1.5)]])
T='050'
def cyclic(Z,G,B,q):
    """Z[M,k]: row (destination) for every column; negative means a loss.
    G[R,M,k]: independent colors by trial/launch/site. B: region of each home."""
    R,M,k=G.shape;nc=B.max()+1
    a,j=np.nonzero(Z>=0)
    i=Z[a,j];code=(G[:,a,i]-G[:,a,j])%q
    addr=((a*nc+B[i])*q+code)
    return np.stack([np.bincount(row,minlength=M*nc*q).reshape(M,nc,q) for row in addr])
def signals(A):
    q=A.shape[-1]
    H=A.sum(-1)
    if q==3:
        Y=1.5*A[...,0]-.5*H
        J=(A[...,1]-A[...,2])*np.sqrt(.75)
    else:
        Y=2.*A[...,0]-H
        J=np.zeros_like(Y)
    return H,Y,J
def log_factors(D,BP,P,lo,hi,den):
    # D[R,pairs], BP[R,A,M], matching indices [match,M/2].
    R=D.shape[0]
    X=(D[:,None,:]-BP[:,:,lo]-BP[:,:,hi])/den[None,:,None]
    assert X.min()>=-1-1.e-11
    blocks=[]
    for lam in LAM:
        with np.errstate(divide='ignore'):
            v=np.log(np.maximum(0.,1+lam*X))
            blocks.append(logmean(v[:,:,P].sum(-1),2))
    return np.stack(blocks,axis=-1)
def orth(A,k,paired):
    """SOLO table input. No labels, per-site returns or previous particle tracks here."""
    q=A.shape[-1]
    H,Y,J=signals(A)
    M=H.shape[1]
    H0=H.sum(-1);Y0=Y.sum(-1);J2=(J**2).sum(-1)
    assert H0.max()<=k
    a=AL[None,:,None]
    if q==3:
        budget=2*H0[:,None]-(1+2*a)*Y0[:,None]-3*J2[:,None]+a*a*k
        den=2*k*(2.5+AL+AL*AL)
    else:
        budget=3*H0[:,None]-(2+2*a)*Y0[:,None]+a*a*k
        den=2*k*(5+2*AL+AL*AL)
    lo,hi=np.triu_indices(M,1)
    targets=np.zeros((M,M),int)
    targets[lo,hi]=np.arange(len(lo));targets+=targets.T.copy()
    ix=targets[paired[:,:,0],paired[:,:,1]]
    diff=Y[:,lo]-Y[:,hi]
    p=(np.maximum(diff,0)**2).sum(2)
    m=(np.minimum(diff,0)**2).sum(2)
    D=np.minimum(p,m)
    logs=log_factors(D,budget,ix,lo,hi,den)
    fix=log_factors(p+m,budget,ix,lo,hi,den)
    sumstats=np.column_stack([H0.mean(1)/k,Y0.mean(1)/k,J2.mean(1)/k,
        D.mean(1)/(2*k),budget[:,2].mean(1)/k,(D.mean(1)/2-budget[:,2].mean(1))/k])
    return logs,fix,sumstats
def shared_table(Z,G,B):
    # G[trials,pairs,k]. Pair masks are shared between two launches.
    R,m,k=G.shape
    nc=B.max()+1
    a,j=np.nonzero((Z>=0)&(B[Z]==B[None,:]));i=Z[a,j]
    h=((a*nc+B[i])*9+3*G[:,a//2,i]+G[:,a//2,j])
    A=np.stack([np.bincount(line,minlength=2*m*nc*9) for line in h])
    return A.reshape(R,m,2,nc,3,3)
def shared(A,k):
    D=C.T@(A[:,:,0]-A[:,:,1])@C
    return (D[...,0,0]*D[...,1,1]-D[...,0,1]*D[...,1,0]).sum(2)/(2*k)
def full_target(Z,B):
    M,k=Z.shape;j=np.arange(k)
    h=Z==j
    inside=(Z>=0)&(B[Z]==B)
    from clock_statistics import cells,norms,both
    R=cells(h.astype(float),B)
    cross=np.stack([((Z[:,z]==j)&b).sum(1) for z,b in zip(Z,inside)])
    assert np.array_equal(cross,cross.T)
    D=(norms(R)-both(np.diag(cross))+2*cross)/(2*k)
    return D[::2,1::2].diagonal().mean(),D[np.triu_indices(M,1)].mean()
def enumerate_all():
    logs=[]
    k=3
    maps=np.array(list(product(range(-1,k),repeat=k)))
    matrices=np.eye(k+1)[maps][:,:,:k].transpose(0,2,1)
    # All 64 maps, both binary and ternary phases; includes duplicate target hits.
    trial=np.array(list(product(range(3),repeat=k)))
    for B in [np.zeros(k,int),np.array([0,0,1]),np.arange(k)]:
        for q in (2,3):
            colors=np.array(list(product(range(q),repeat=k)))
            codes=np.broadcast_to(colors[:,None],(len(colors),len(maps),k))
            A0=cyclic(maps,codes,B,q)
            H,Y,J=signals(A0)
            h=maps==np.arange(k)
            for b in np.unique(B):
                ok=B==b;a=matrices[:,ok,:][:,:,ok]
                c=(a*a.transpose(0,2,1)).sum((1,2))-h[:,ok].sum(1)
                R=h[:,ok].sum(1)
                res=matrices[:,ok].sum((1,2))
                logs.extend([np.max(abs(Y[:,:,b].mean(0)-R)),np.max(abs(H[:,:,b]-res)),
                             np.max(abs(Y[:,:,b].var(0)-(res-R+c)/(q-1)))])
                if q==3:logs.append(np.max(abs((J[:,:,b]**2).mean(0)-(res-R-c)/2)))
            P=clockmatch(64,T,12,2)
            orth(A0,k,P)
        # All ordered pairs of maps, and all 27 colorings.
        left,right=np.indices((len(maps),len(maps))).reshape(2,-1)
        pair=np.stack((maps[left],maps[right]),axis=1).reshape(-1,k)
        A=shared_table(pair,np.broadcast_to(trial[:,None],(27,len(left),k)),B)
        emp=shared(A,k).mean(0)
        X=matrices[left]-matrices[right];exact=np.zeros(len(X))
        for b in np.unique(B):
            D=X[:,B==b][:,:,B==b]
            exact+=(np.trace(D,axis1=1,axis2=2)**2-np.einsum('rij,rji->r',D,D))/(2*k)
        logs.append(np.max(abs(emp-exact)))
        d=full_target(maps,B)
        logs.extend([abs(d[1]-exact.reshape(64,64)[np.triu_indices(64,1)].mean()),
                     abs(d[0]-exact.reshape(64,64)[::2,1::2].diagonal().mean())])
    # Direct S3 terminal law for swaps vs balanced turns at exposure t=.5.
    from exchange import full
    p,q=(full(3,np.ones(3),[(0,1,2)],[g],'fixed',.5) for g in (0,1))
    perms=np.array(list(permutations(range(k))))
    for z in product(range(2),repeat=k):
        outcomes=np.array(z)[np.argsort(perms,1)]
        for y in np.unique(outcomes,axis=0):logs.append(abs((p-q)[(outcomes==y).all(1)].sum()))
    pair=np.stack([np.repeat(perms,6,0),np.tile(perms,(6,1))],1).reshape(-1,k)
    A=shared_table(pair,np.broadcast_to(trial[:,None],(27,36,k)),np.zeros(k,int))
    target=shared(A,3).mean(0).reshape(6,6)
    logs.extend([abs(p@target@p),abs(q@target@q-2*(1-np.exp(-3))/3)])
    assert max(logs)<1.e-12, max(logs)
    report=dict(largest=max(logs),checks=len(logs),maps=64,pairs=4096,assignments=27,views=3,swap=p@target@p,turn=q@target@q)
    Path('checks/paint.json').write_text(json.dumps(report,indent=1)+'\n')
    print(report)
def codes(trials,g,q,ID,M,k,shared=False):
    return np.stack([np.random.default_rng([620441 if shared else 620440,g,q,ID,t]).integers(q,size=(M,k),dtype=np.int64) for t in trials])
def by_start(x,L,Z,g,ID,mode,nt):
    M,k=Z.shape
    pairs=clockmatch(M,T,ID,2)
    rec={};tableqa=[];det=[];draws=[]
    for q in [2,3]:
        values=[];fixed=[];basic=[]
        for t in range(0,nt,8):
            G=codes(range(t,min(t+8,nt)),g,q,ID,M,k)
            part=[]
            for d in DSET:
                A=cyclic(Z,G,grid(x,L,d),q)
                part.append(orth(A,k,pairs))
            values.append(np.stack([z[0] for z in part],axis=1))
            fixed.append(np.stack([z[1] for z in part],axis=1))
            basic.append(np.stack([z[2] for z in part],axis=1))
        rec[q]=np.stack([np.concatenate(values),np.concatenate(fixed)])
        row=np.concatenate(basic)
        for di,d in enumerate(DSET):
            r=row[0,di]
            tableqa.append(dict(g=g,mode=mode,id=ID,q=q,d=d,H=r[0],Y=r[1],J2=r[2],D=r[3],budget=r[4],G=r[5]))
    if mode=='raw':
        for d in [1,2,4]:
            B=grid(x,L,d)
            paired,allv=full_target(Z,B)
            est=[]
            for t in range(0,nt,10):
                G=codes(range(t,min(t+10,nt)),g,3,ID,M//2,k,True)
                est.append(shared(shared_table(Z,G,B),k).mean(1))
            z=np.concatenate(est)
            det.append(dict(g=g,id=ID,d=d,direct=allv,paired=paired,trial0=z[0],auxmean=z[1:].mean(),
                           auxse=z[1:].std(ddof=1)/np.sqrt(len(z)-1)))
            draws.append(z)
    return rec,tableqa,det,draws
def main(g):
    assert json.loads(Path('checks/paint.json').read_text())['largest']<1.e-12
    ids=cases(T,2) if g==2 else g4ids
    rows=[];details=[];seeds=[];tables=[];det=[];allshots=[]
    t=time.monotonic()
    totals={};bank={}
    for j,ID in enumerate(ids):
        if g==2:
            x,L,_,H,_,_=ka(2,T,ID)
            Zs=dict(raw=H[-1])
        else:
            _,x,L,_,zs=g4raw(ID);Zs={z:zs[z] for z in ['raw','iid','waves']}
        for mode,Z in Zs.items():
            rec,qa,res,paints=by_start(x,L,Z,g,ID,mode,129 if mode=='raw' else 1)
            tables.extend(qa);det.extend(res)
            if mode=='raw':allshots.append(paints)
            for q,trial in rec.items():
                key=(q,mode)
                if key not in totals:totals[key]=np.zeros_like(trial);bank[key]=[]
                totals[key]+=trial
                bank[key].append(trial[:,0])
        print(g,j+1,len(ids),round(time.monotonic()-t,1),flush=True)
    for (q,mode),v in totals.items():
        for j,name in enumerate(['order','fixed']):
            w=v[j];e=logmean(w.reshape(len(w),-1),1)/np.log(10)
            r=dict(g=g,mode=mode,q=q,test=name,logE=e[0])
            if mode=='raw':
                r.update(pass80=int((e[1:]>=math.log10(80)).sum()),p05=np.quantile(e[1:],.05),median=np.median(e[1:]),p95=np.quantile(e[1:],.95))
                for trial,val in enumerate(e):seeds.append(dict(g=g,q=q,test=name,trial=trial,logE=val))
            for idx,d in enumerate(DSET):r['log_d'+str(d)]=logmean(w[0,idx])/np.log(10)
            rows.append(r)
            for p,z in np.ndenumerate(w[0]):
                di,a,l=p
                details.append(dict(g=g,mode=mode,q=q,test=name,d=DSET[di],alpha=AL[a],bet=LAM[l],logE=z/np.log(10)))
        np.savez_compressed(out/f'G{g}_{mode}_q{q}.npz',logs=np.stack(bank[q,mode]))
    for key,z in [('tests',rows),('detail',details),('seeds',seeds),('statistics',tables),('signed',det)]:
        table(out/f'G{g}_{key}.csv',z)
    np.savez_compressed(out/f'G{g}_shared.npz',per_start=np.asarray(allshots))
if __name__=='__main__':
    if sys.argv[1]=='test':enumerate_all()
    else:main(int(sys.argv[1]))

