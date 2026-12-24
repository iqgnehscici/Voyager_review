"""C1, C2, C3 of the locked protocol 04. Column action and direct independent subgroup-vector test."""
from pathlib import Path
from itertools import combinations, permutations, product
import csv, json
import numpy as np
from scipy.linalg import expm,eigh
from scipy.optimize import minimize
from scipy.stats import norm
from exchange import generator,states,pmats,trans,events,lap,incidence,rates,act,full
out=Path('results/parity')
out.mkdir(exist_ok=True,parents=True)
def write(name,rows):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
def report(name,D):
    f=lambda x:x.item() if isinstance(x,np.generic) else x.tolist()
    text=json.dumps(D,default=f,indent=2)
    (out/(name+'.json')).write_text(text+'\n')
    print(name,text)
def parts(n,a=(0,)):
    if n==len(a):yield a
    else:
        for k in range(max(a)+2):yield from parts(n,a+(k,))
def mergers(b):
    for u,v in combinations(range(max(b)+1),2):
        yield tuple(u if x==v else x-(x>v) for x in b)
def peak(D,k,x):
    D[k]=max(D.get(k,0.),float(np.max(abs(np.asarray(x)))))
def design(n,h):
    rng=np.random.default_rng([42621,n,h])
    E=list(combinations(range(n),2))
    F=[(0,1,2)]+([(0,1,3)] if n>3 else [])
    mask=np.array([(h<8 or j==i+1 or any(i in f and j in f for f in F)) for i,j in E])
    mask|=rng.random(len(E))<.18
    w=mask*2**rng.uniform(-1,1,len(E))
    if h<8:F=list(combinations(range(n),3))
    B=incidence(n,F)
    nu=np.maximum(B.sum(1),1)
    g=np.array([(w/nu)[z>0].min() for z in B.T])*[0,.25,.75,1][h%4]
    scale=w.sum()-g.sum()
    driven_edges=rng.integers(len(E),size=6*n)
    driven_dose=rng.uniform(0,2,6*n)
    return w/scale,F,g/scale,[(E[e],d) for e,d in zip(driven_edges,driven_dose)]
def drive(n,sched):
    p=np.zeros(len(states(n)));p[0]=1.
    for (i,j),w in sched:
        m=np.arange(n);m[i],m[j]=j,i
        a=-np.expm1(-2*w)/2
        p=(1-a)*p+a*p[trans(n,tuple(m))]
    return p
def cosets(n):
    b=list(parts(n));S=states(n)
    take=np.unique(np.linspace(0,len(b)-1,min(len(b),9)).astype(int))
    ids=np.array([np.unique(np.asarray(c)[S],axis=0,return_inverse=True)[1].reshape(-1) for c in b])
    H=(ids==ids[:,0,None]).astype(float)
    sign=np.round(np.linalg.det(pmats(n)))
    edges=np.array([(i,b.index(u)) for i,x in enumerate(b) for u in mergers(x)])
    assert np.all(sign*sign==1)
    return b,take,ids,H,sign,edges
def collision(v,ids):
    return np.array([np.square(np.bincount(m,weights=v)).sum() for m in ids])
def checks():
    rows=[];driven=[];dev={};times=np.array([.02,.05,.1,.2,.4,.8,1.6,3.2])
    counts=dict(merges=0,direct=0,static=0,driven=0,host_views=0)
    for n in range(3,7):
        b,I,ids,H,sign,edges=cosets(n)
        size=len(sign)
        for h in range(16):
            w,F,g,sched=design(n,h); G=generator(n,w,F,g)
            B=G[:,0].toarray().ravel();B[0]=0
            peak(dev,'dose',sum(B)-1)
            e=(B*(sign>0));o=(B*(sign<0))
            O=sum(o);He=H@e;Ho=H@o
            Ve=sum(e)-He;Vo=O-Ho
            visible=Ve+Vo; q=Ve-Vo
            counts['host_views']+=len(b)
            # Merge check. Directly enumerate moves crossing one resolution only.
            d,c=edges.T
            D=H[c]-H[d];assert np.all(D>=0)
            peak(dev,'merge even',Ve[d]-Ve[c]-D@e)
            peak(dev,'merge odd',Ho[c]-Ho[d]-D@o)
            counts['merges']+=len(d)
            v=H[I]/np.sqrt(H[I].sum(axis=1,keepdims=True))
            U=np.column_stack((np.eye(size,1)[:,0],v.T,v.T*sign[:,None]))
            paths=[];last=None
            # Separate evaluation of each time against single-vector probability.
            for t in np.r_[times,2*times[-1]]:
                X=act(G,U,'fixed',t)
                p=X[:,0]; A=p@sign; f=H@(p*sign);p0=H@p
                peak(dev,'subgroup f',f[I]-(U[:,1+len(I):]*X[:,1+len(I):]).sum(0))
                peak(dev,'subgroup p',p0[I]-(U[:,1:1+len(I)]*X[:,1:1+len(I)]).sum(0))
                counts['direct']+=len(I)
                Y=act(G,U[:,0],'fixed',t)
                peak(dev,'one-vector law',p-Y)
                peak(dev,'sign',A-np.exp(-2*t*O))
                S=np.tensordot(Y,pmats(n),1)
                peak(dev,'tracer operator',S-expm(-t*lap(n,w)))
                peak(dev,'det identity',np.linalg.slogdet(S)[1]+t*(2*O+3*sum(e)))
                W=A-f
                if last is not None:peak(dev,'replica',W-last)
                last=A*A-collision(p*sign,ids)
                if t>times[-1]:continue
                counts['static']+=len(b)
                paths.append(W)
                assert A>0 and min(f)>0
                lo=np.log(A/f)/t
                for i,x in enumerate(b):
                    rows.append(dict(n=n,h=h,view=''.join(map(str,x)),time=t,
                        Vodd=Vo[i],Veven=Ve[i],Hodd=Ho[i],excess=q[i],a=A,coarse_return=p0[i],
                        f=f[i],W=W[i],Wrep=last[i],lower=lo[i]))
            for rev in range(2):
                p=drive(n,sched[::1-2*rev]);v=p*sign;A=sum(v)
                W=A-H@v;W2=A*A-collision(v,ids)
                for i,x in enumerate(b):
                    driven.append(dict(n=n,h=h,reverse=rev,view=''.join(map(str,x)),W=W[i],W2=W2[i]))
                counts['driven']+=len(b)
            print('C1',n,h,len(b),flush=True) if h==15 else None
    bad=max(r['lower']-r['excess'] for r in rows)
    tr=sum(r['excess']>1e-14 for r in rows)
    paths=np.array([r['W'] for r in rows])
    a=[k for k in rows if k['excess']<=1e-14 and k['W']>1e-12]
    paths={}
    for r in rows:paths.setdefault((r['n'],r['h'],r['view']),[]).append(r)
    rev_fail=0;rev_ok=0;noalert=0;maj=0
    up=0.
    for path in paths.values():
        W=np.array([r['W'] for r in path])
        rev_fail+=int(any((W[1:]>1e-12)&(np.minimum.accumulate(W[:-1])< -1e-12)))
        rev_ok+=int(any((W[1:]< -1e-12)&(np.maximum.accumulate(W[:-1])>1e-12)))
        noalert+=int(max(W)<=1e-12 and path[0]['excess']>1e-14)
        maj+=int(path[0]['excess']>1e-14)
        up=max(up,max(np.diff([r['lower'] for r in path])))
    toy=[((0,1),-.5*np.log(.02)),((1,2),-.5*np.log(.02)),((0,2),-.5*np.log(.02))]
    p=drive(3,toy);v=p*np.linalg.det(pmats(3));M=states(3)[:,0]
    fake=dict(p=p,W=v[M!=0].sum(),W2=v.sum()**2-collision(v,[M])[0])
    write('C1',rows);write('C1_driven',driven)
    D=dict(counts=counts,max_differences=dev,majorities=tr,majority_views=maj,views_missed=noalert,
      positive=sum(r['W']>1e-12 for r in rows),false_positive=len(a),reversals=rev_ok,
      spurious_reversal=rev_fail,max_bound_error=bad,max_upward_error=up,driven_naive_false_positive=sum(r['W']>1e-12 for r in driven),
      driven_replica_false_positive=sum(r['W2']>1e-12 for r in driven),driver=fake)
    report('C1',D)
    assert max(v for k,v in dev.items() if k!='det identity')<1e-12 and dev['det identity']<1e-10
    assert not a and not rev_fail and bad<1e-10 and not D['driven_replica_false_positive']
if __name__=="__main__":checks()

