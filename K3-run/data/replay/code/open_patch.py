"""C4 validation. Distinct ordered tags, independent walkers, scalar exterior powers."""
from itertools import permutations,product,combinations
from functools import lru_cache
import csv,json,math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,solve
from scipy.optimize import brentq
dest=Path('results/local');dest.mkdir(exist_ok=True)
@lru_cache(None)
def basis(n,k):
    a=np.array(list(permutations(range(n),k)))
    g=n**np.arange(k-1,-1,-1)
    pos=a@g;inv=np.full(n**k,-1)
    inv[pos]=np.arange(len(pos))
    fam=[]
    for v in [*combinations(range(n),2),(0,1,2),(2,1,0)]:
        z=np.arange(n)
        z[list(v)]=np.roll(v,-1)
        fam.append(inv[z[a]@g])
    return a,g,pos,np.array(fam)

def gen(n,k,w,rotate=0.):
    a,g,pos,fam=basis(n,k);m=len(a)
    r=np.r_[w,rotate,rotate]
    for j,(x,y) in enumerate(combinations(range(n),2)):
        if y<=2:r[j]-=rotate
    assert min(r)>-1e-13
    L=np.eye(m)*r.sum()
    for R,p in zip(r,fam):
        L[p,np.arange(m)]-=R
    assert abs(L-L.T).max()<1.e-13
    return L
def flag(n,k,parts):
    a,g,pos,_=basis(n,k)
    vec=np.zeros(len(a))
    for row in product(*(permutations(c) for c in parts)):
        z=list(sum(row,()))
        target=np.where(np.all(a==z,axis=1))[0][0]
        vec[target]=(-1)**sum(x>y for v in row for j,x in enumerate(v) for y in v[j+1:])
    return vec/np.linalg.norm(vec)
def mspec(l,U,part):
    c=np.array(list(combinations(range(len(l)),len(part))))
    a=U[np.array(part)[:,None,None],c.T[None,:,:]].transpose(2,0,1)
    out=(l[c].sum(1),np.linalg.det(a)**2)
    assert abs(out[1].sum()-1)<1e-12
    return out
def pspec(l,U,parts):
    q=np.array([0.]);v=np.array([1.])
    for a in parts:
        t,h=mspec(l,U,a)
        q=(q[:,None]+t[None,:]).ravel()
        v=(v[:,None]*h[None,:]).ravel()
    return q,v
def eig(H):
    z,V=eigh(H,driver='evd')
    assert min(z)>-1.e-12
    z[np.abs(z)<1.e-13]=0.
    return z,V
def atom(l,v,t):return v@np.exp(-t*l)
def resol(l,v,s):return v@(s/(s+l))
def geometric(l,v,q,D):
    a=np.exp(-D*l)
    return v@((1-q)*a/(1-q*a))
def cut(l,v,q,D,J=50):
    a=np.exp(-D*l)
    return v@((1-q)*a*(1-(q*a)**J)/(1-q*a))
def onefloor(y,u):
    x=max(0,min(1,y))
    if u>=1:return x
    if x<=math.exp(u-1):return x*u*math.exp(1-u)
    return u/(u-math.log(x))
@lru_cache(None)
def contact(u):
    # derivative equality in the variable a=-log(x)
    fun=lambda a:u*math.expm1(a)-a*(u+a)
    return math.exp(-brentq(fun,2-u,100.))
def oneroof(y,u):
    x=max(0,min(1,y))
    if x<=0:return 0.
    if u>=2 or x<=contact(u):return u/(u-math.log(x))
    p=contact(u); f=u/(u-math.log(p))
    return f+(x-p)*(1-f)/(1-p)
def action(v,n,k,Q):
    u=v.reshape([n]*k+[-1])
    return sum(np.moveaxis(np.tensordot(Q,u,axes=(1,j)),0,j) for j in range(k)).reshape(v.shape)
def indep(v,n,k,U):
    u=v.reshape([n]*k+[-1])
    for j in range(k):
        u=np.moveaxis(np.tensordot(U.T,u,axes=(1,j)),0,j)
    return u.reshape(v.shape)
def probes(n,k,Q,L,rng):
    _,_,idx,_=basis(n,k)
    l,U=eig(Q)
    lv=np.array([sum(p) for p in product(l,repeat=k)])
    full=rng.normal(size=(n**k,4))
    full/=np.linalg.norm(full,axis=0)
    b=rng.normal(size=(len(idx),4));b/=np.linalg.norm(b,axis=0)
    ext=np.zeros_like(full);ext[idx,:]=b
    T=indep(ext,n,k,U)
    E=np.sum(full*action(full,n,k,Q),0)-np.sum(full[idx]*(L@full[idx]),0)
    assert abs((T*T).sum(0)-1).max()<1.e-12
    return E.min(),b,lv,T
def allruns():
    out=[];probe=[];rng=np.random.default_rng(620434);D=.1
    for n in range(3,8):
        edges=list(combinations(range(n),2))
        for h in range(9):
            w=(np.exp(rng.uniform(-2,2,len(edges))) if h!=8 else np.array([float((i<n//2)==(j<n//2)) for i,j in edges]))
            w*=n/(2*w.sum())
            Q=gen(n,1,w);l,U=eig(Q)
            for k in range(2,min(n,4)+1):
                A=gen(n,k,w)
                pmin,b,lv,T=probes(n,k,Q,A,rng)
                cells=[((0,),tuple(range(1,k)))]
                if k>2:cells.append(tuple((i,) for i in range(k)))
                parts=(tuple(range(k)),)
                tag0=flag(n,k,parts)
                det=mspec(l,U,parts[0])
                both=[0.,.8*min(w[j] for j,(x,y) in enumerate(edges) if y<=2)] if h!=8 else [0.]
                for t in both:
                    L=A if t==0 else gen(n,k,w,t)
                    H,V=eig(L)
                    a=H,(V.T@tag0)**2
                    flags=[flag(n,k,p) for p in cells]
                    spectra=[(H,(V.T@z)**2) for z in flags]
                    prods=[pspec(l,U,p) for p in cells]
                    for s in (.1,1.,10.):
                        Z=np.column_stack([b,tag0,*flags]);rhs=s*Z
                        G=Z.T@solve(L+s*np.eye(len(L)),rhs,assume_a='pos')
                        gap=G[:4,:4]-T.T@((s/(s+lv))[:,None]*T)
                        desc=dict(n=n,host=h,k=k,g=t,s=s)
                        probe.append(dict(**desc,min_form=pmin,min_comparison=np.linalg.eigvalsh(gap).min()))
                        for j,(f,prod) in enumerate(zip(spectra,prods)):
                            ar,fr,pr,dr=[resol(*u,s) for u in (a,f,prod,det)]
                            q=math.exp(-s*D)
                            kap=1+math.expm1(-s*D)/(s*D)
                            ag,fg=geometric(*a,q,D),geometric(*f,q,D)
                            ac,fc=cut(*a,q,D),cut(*f,q,D)
                            y=atom(*a,D);z=atom(*f,D)
                            out.append(dict(**desc,view=j,A=ar,F=fr,prod=pr,det=dr,SNR=ar-fr,
                                  err=max(abs(ar-G[4,4]),abs(fr-G[5+j,5+j])),Fprod=fr-pr,proddet=pr-dr,
                                  Ag=ag,Fg=fg,ceil=fg+kap*(1-fg)-ag,
                                  truncated=fc+q**50+kap*(1-fc-q**50)-ac,
                                  floor=ar-onefloor(y,s*D),roof=oneroof(z,s*D)-fr,
                                  observed=onefloor(y,s*D)-oneroof(z,s*D)))
        print('verified',n,'ordered dimensions up to',len(L),flush=True)
    for name,rs in [('test',out),('probes',probe)]:
        with (dest/(name+'.csv')).open('w') as f:
            wr=csv.DictWriter(f,list(rs[0]),lineterminator='\n')
            wr.writeheader();wr.writerows(rs)
    p0=[r for r in out if not r['g']]
    alt=[r for r in out if r['g']]
    report=dict(cases=len(out),pures=len(p0),turns=len(alt),probes=len(probe),
        maxabs=max(r['err'] for r in out),det=max(abs(r['A']-r['det']) for r in p0),
        min_form=min(r['min_form'] for r in probe),minop=min(r['min_comparison'] for r in probe),
        **{k:min(r[k] for r in out) for k in ['floor','roof','Fprod','proddet']},
        **{k:min(r[k] for r in p0) for k in ['ceil','truncated']},
        **{'count_'+k:sum(r[k]*d>1.e-12 for r in alt) for k,d in [('SNR',1),('ceil',-1),('truncated',-1),('observed',1)]})
    (dest/'summary.json').write_text(json.dumps(report,indent=2,default=lambda x:x.item())+'\n')
    print(report)
    assert max(report['maxabs'],report['det'])<1.e-12
    assert min(v for v in report.values())>=-1e-12
def examples():
    rows=[]
    for tag,w,D in [('R417',[2.909684098,.28640742,.000000536,.105806187,.002700901,.372451295,.006387227,8,.000000536,.000000536],1.),
                    ('rat',[15,3,0,1,0,5,0,28,0,0],1/6)]:
        L=gen(5,3,w)
        H,V=eig(L)
        a=H,(V.T@flag(5,3,((2,3,4),)))**2
        f=H,(V.T@flag(5,3,((4,),(2,3))))**2
        for q in [.01,.1,.5]:
            s=-np.log(q)/D
            ag,fg=geometric(*a,q,D),geometric(*f,q,D)
            kap=1+math.expm1(-s*D)/(s*D)
            rows.append(dict(tag=tag,q=q,delta=D,W=atom(*a,D)-atom(*f,D),
                    geo=ag-fg,margin=kap*(1-fg),exp=resol(*a,s)-resol(*f,s)))
    (dest/'counter.json').write_text(json.dumps(rows,indent=2)+'\n')
    print(rows)
if __name__=='__main__':
    examples();allruns()

