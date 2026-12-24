"""E: joint forecast of one hidden five-site program from endpoint samples."""
import json,csv,sys
from pathlib import Path
import numpy as np
from scipy.special import exprel
from scipy.stats import norm
from exchange import five,basis,pmats,wedges,states,full,excess,records,lap,incidence,lift,pairs,zdir,trans,tagged_second
from scipy.linalg import expm
dest=Path('results/forecast');dest.mkdir(exist_ok=True)
n,w,faces,g,labels=five()
T=.09;Q=.18;A=lift(lap(n,w));U=basis(n,faces)
Op=np.einsum('ia,ja->aij',U,U)
gram=(U.T@U)**2
P=pmats(n);EP=wedges(n);d=P.shape[0]
y=np.einsum('ia,rij,ja->ra',U,EP,U)
Z=zdir(labels)
In=incidence(n,faces)
edge=pairs(n)
Lstack=np.array([lift(lap(n,row)) for row in np.eye(len(w))])
F,R,Det=records(n,labels)
root=np.sqrt(np.bincount(labels)/n)
Q2=np.linalg.qr(np.column_stack((root,np.eye(3))))[0][:,1:]
Fc=Q2.T@F@Q2
assert max(abs(np.linalg.det(Fc)-Det))<1.e-12
K=(Det[:,None]+Det[None,:])-np.linalg.det(Fc[:,None]+Fc[None,:])/2
assert np.max(abs(np.diagonal(K)))<1e-12
np.fill_diagonal(K,0.)
def signal(p):
    Fp=np.einsum('...i,ijk->...jk',p,Fc)
    return p@Det-np.linalg.det(Fp)
def Ustats(p,N):
    f=K@p
    sig=p@f;assert abs(sig-signal(p))<1e-12
    v1=(f**2)@p-sig*sig
    v2=p@(K*K)@p-sig*sig-2*v1
    return N/(N-1)*sig,np.sqrt(4*v1/N+2*v2/(N*(N-1))),v1,v2
def laws(w1,g1,t):
    return full(5,w1,faces,g1,'fixed',t)
def shot(x):
    return np.einsum('...i,ijk->...jk',x,P)
def mg(p):return np.einsum('...i,ijk->...jk',p,EP)
def matrixlog(a):
    l,v=np.linalg.eigh(.5*(a+np.swapaxes(a,-1,-2)))
    if l.min()<=0:raise ValueError('Nonpositive empirical matrix')
    return (v*(-np.log(l)/T)[...,None,:])@np.swapaxes(v,-1,-2)
def tracer(p):
    L=matrixlog(shot(p))
    b0=-L[...,edge[0],edge[1]];b=np.maximum(0,b0)
    cap=np.where(In,b[...,None],np.inf).min(-2)
    return b,b0,np.einsum('...i,ijk->...jk',b,Lstack),cap
def expinfo(a,h,jac=False):
    H=a-np.einsum('...i,ijk->...jk',6*h,Op)
    l,V=np.linalg.eigh(H)
    e=-l*T
    v=np.swapaxes(V,-1,-2)@U
    ys=(np.exp(e)[...,None]*v**2).sum(-2)
    if not jac:return ys
    dd=e[...,None,:]-e[..., :,None]
    I=np.exp(e[..., :,None])*exprel(dd)
    # J_fc=6t sum_ij exp[-lambda_i,-lambda_j] v_if v_ic v_jf v_jc
    q=(v[..., :, :,None]*v[..., :,None,:]).reshape(len(a),10,4)
    return ys,6*T*((I@q)*q).sum(-2).reshape(-1,2,2)
def inverse(a,yval,cap,con=True):
    # Newton active-set solve for a 2D box; enumerate both 1D faces at each step.
    a=np.reshape(a,(-1,10,10)); yy=np.reshape(yval,(-1,2)); cap=cap.reshape(-1,2)
    x=.8*cap
    for it in range(20):
        v,J=expinfo(a,x,True);r=v-yy
        if con:
            residual=x-np.clip(x-r,0,cap)
        else:residual=r
        if np.max(abs(residual))<1.e-12:break
        step=np.linalg.solve(J,r[...,None])[...,0]
        u=x-step
        if con:
            # For quadratic Newton subproblem, check all projected candidates.
            C=[np.clip(u,0,cap)]
            for i in (0,1):
                j=1-i
                for z in [np.zeros(len(x)),cap[:,i]]:
                    x1=u.copy();x1[:,i]=z
                    x1[:,j]=np.clip(u[:,j]-J[:,j,i]/J[:,j,j]*(z-u[:,i]),0,cap[:,j])
                    C.append(x1)
            C=np.stack(C,1)
            score=np.einsum('nli,nij,nlj->nl',C-u[:,None],J,C-u[:,None])
            x=C[np.arange(len(x)),np.argmin(score,1)]
        else:x=u
    assert np.max(abs(residual))<1.e-10
    return x
def forecast(a,h):
    H=a-np.einsum('...i,ijk->...jk',6*h,Op)
    def f(L):
        l,V=np.linalg.eigh(L)
        return (((np.swapaxes(V,-1,-2)@Z)**2)*np.exp(-l)).sum(-1)
    return f(H)-f(a)
def fit(p):
    b,b0,A0,cap=tracer(p)
    ghat=inverse(A0,p@y,cap,True)
    return b,b0,A0,cap,ghat
def estimate(p):
    b,b0,A0,cap,ghat=fit(p)
    return forecast(A0,ghat)
def plan():
    p= laws(w,g,1.)
    sig=signal(p)
    N=5
    _,_,v1,v2=Ustats(p,N)
    B=(36*4*v1/sig**2)
    N=max(5,5*int(np.floor(B/5)))
    while 6*Ustats(p,N)[1]>abs(sig):N+=5
    assert (N==5 or 6*Ustats(p,N-5)[1]>abs(sig))
    b,b0,A0,cap,ghat=fit(laws(w,g,T))
    assert max(abs(ghat[0]-g))<1e-8
    f=float(forecast(A0,ghat)[0])
    tags=(tagged_second(n,w,faces,g,labels,'fixed',1.)-tagged_second(n,w,faces,0*g,labels,'fixed',1.))[0]
    assert max(abs(tags-sig),abs(f-sig))<1.e-12
    p0=laws(w,g*0,1.)
    val=Det**2@(p+p0)-(Det@p)**2-(Det@p0)**2
    return dict(target=sig,first=v1,second=v2,n=N,total=2*N,se=Ustats(p,N)[1],pair_total=2*int(np.ceil(36*val/sig**2)),
            X1=float(forecast(A,g*[1,0])),X2=float(forecast(A,g*[0,1])),population_fit=ghat[0].tolist(),
            abs_error=abs(f-tags))
def write(name,rows):
    with (dest/name).open('w') as f:
        wt=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        wt.writeheader();wt.writerows(rows)
def run():
    plan0=plan();N=plan0['n'];n1=N*3//5;n2=N*2//5
    true=plan0['target'];score=[];ctrl=[]
    pc,pa,pt=(laws(w,g,t) for t in (T,Q,1.))
    z=norm.ppf(1-.05/8)
    names=['p_spurious','y1','y2']
    for seed in range(20):
        rng=np.random.default_rng([620436,seed])
        p=rng.multinomial(n1,pc)/n1
        audit=rng.multinomial(n2,pa)/n2
        hold=rng.multinomial(N,pt)/N
        b,b0,a,cap,gh=fit(p);gh=gh[0]
        u=inverse(a,p@y,cap,False)[0]
        Hfull=matrixlog(mg(p));u2=np.linalg.solve(gram,np.einsum('aij,ij->a',Op,a-Hfull))/6
        pred=forecast(a,gh)
        add=forecast(a,gh*[1,0])+forecast(a,gh*[0,1])
        sm=expm(-lap(n,b)*Q)
        ym=np.diag(U.T@expm(-(a-6*(U*gh)@U.T)*Q)@U)
        audit_max=max(np.abs(shot(audit)-sm).max(),abs(audit@y-ym).max())
        pri,se,_,_=Ustats(hold,N)
        boot=np.random.default_rng([620437,seed])
        model=boot.multinomial(n1,laws(b,gh,T),size=1024)/n1
        test=boot.multinomial(N,laws(b,gh,1.),size=1024)/N
        pr=estimate(model)
        discrepancy=(signal(test)*N/(N-1))-pr
        lo,hi=pred+np.quantile(discrepancy,[.00625,.99375])
        low,high=pri-z*se,pri+z*se
        out=dict(seed=seed,g1=gh[0],g2=gh[1],max_w_err=abs(b-w).max(),
                 neg_edges=int(sum(b0<0)),inf=int((b0<0).any() or (u<0).any() or (u>cap).any()),
                 free1=u[0],free2=u[1],full1=u2[0],full2=u2[1],
                 faceerr=max(abs(u-g)),fullerr=max(abs(u2-g)),corner=int((gh>=cap-1.e-11).sum()),
                 pred=pred,add=add,full=forecast(a,u2),audit=audit_max,audit_pass=int(audit_max<.002),
                 U=pri,se=se,lower=low,upper=high,lo=lo,hi=hi,covered=int(lo<=pri<=hi),
                 passed=int(pred<0 and high<0 and lo<=pri<=hi))
        score.append(out)
        print(seed,round(pred,8),out['inf'],out['passed'],flush=True)
    for eps in [.005,.02]:
        go=trans(n,(0,2,1,3,4))
        tru=signal(pt*(1-eps)+pt[go]*eps)
        for where in ['test_only','both']:
            pe=pc if where=='test_only' else pc*(1-eps)+pc[go]*eps
            b,b0,a,cap,gh=fit(pe)
            pred=forecast(a,gh)[0]
            ctrl.append(dict(error=eps,scope=where,pred=pred,observed=tru,bias=tru-true,err=tru-pred,
                             U_target=true,g1=gh[0,0],g2=gh[0,1],neg_edges=int(sum(b0<0))))
    write('seeds.csv',score);write('error.csv',ctrl)
    report={**plan0,**{k:sum(r[k] for r in score) for k in ['passed','inf','covered','audit_pass']},
        'neg_add':sum(r['add']<0 for r in score),'neg_pred':sum(r['pred']<0 for r in score),
        'neg_full':sum(r['full']<0 for r in score)}
    (dest/'summary.json').write_text(json.dumps(report,indent=2,default=lambda x:x.item())+'\n')
    print(report)
if __name__=='__main__':
    if len(sys.argv)>1:print(plan())
    else:run()

