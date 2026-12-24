"""D1 and D3. Checks of pulse control, hidden-color movies and sampling costs."""
import json,math,csv
from itertools import permutations,product
from functools import lru_cache
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.linalg import expm
from scipy.stats import poisson
out=Path('results/echo');out.mkdir(exist_ok=True)
def write(name,rows):
    keys=list(dict.fromkeys(q for z in rows for q in z))
    with (out/name).open('w') as f:
        w=csv.DictWriter(f,keys,lineterminator='\n');w.writeheader();w.writerows(rows)
def perm(n,*indices):
    p=np.arange(n);p[list(indices)]=np.roll(indices,-1)
    return p
def transport(S,n,terms):
    d={s:i for i,s in enumerate(S)}
    Q=np.zeros((len(S),len(S)))
    for p,w in terms:
        seen=[d[tuple(p[list(s)])] for s in S]
        Q[seen,np.arange(len(S))]+=w
        Q-=w*np.eye(len(S))
    return expm(Q)
def mid(n,rho,nu,tau,i,j,k):
    return [(perm(n,*v),tau*x/2) for v,x in [((i,j),1-rho),((i,k),1-rho),((j,k),nu-rho),((i,j,k),rho),((i,k,j),rho)]]
def D1():
    rows=[];err=[];reveal=[]
    for n in (4,5,6):
        st=list(permutations(range(n),2));ini=np.eye(len(st))[:,st.index((0,1))]
        vv=np.minimum(np.array(st),2)
        sgn=np.zeros((3,3));sgn[0,1]=sgn[1,2]=sgn[2,0]=1
        sgn-=sgn.T.copy()
        for b,t,a in product((.3,1.,4.),(.5,1.,2.,4.),(.4,1.7)):
            K=transport(st,n,mid(n,1.,1.,t,0,2,3))-transport(st,n,mid(n,0.,1.,t,0,2,3))
            for first,last in [(1,2),(1,3),(0,2),(1,0)]:
                M=K@transport(st,n,[(perm(n,1,2),b*first)])@ini
                Y=transport(st,n,[(perm(n,1,last or 2),a*bool(last))])@M
                P=np.zeros((3,3));np.add.at(P,(vv[:,0],vv[:,1]),Y)
                TV=np.sum(abs(P))/2
                goal=first*bool(last)*(1-np.exp(-2*b))*(1-np.exp(-3*t))*(1-np.exp(-2*a))/8
                sign=1 if last==2 else -1
                diff=np.max(abs(P-sign*goal/3*sgn))
                err.append(max(diff,abs(TV-goal)))
                # Two sequential pulses on distinct reservoir sites. All observed
                # paths split by parity of exchange counts on each individual bond.
                p=(1-np.exp(-b))/2
                prob=0.
                for i,j in product([0,1],repeat=2):
                    ix=perm(n,1,2) if i else np.arange(n)
                    iy=perm(n,1,3) if j else np.arange(n)
                    prob+=int(iy[ix[1]] in (2,3))*p**(i+j)*(1-p)**(2-i-j)
                sharp=(1-((1+np.exp(-b))/2)**2)*(1-np.exp(-3*t))*(1-np.exp(-a))/2
                attained=prob*(1-np.exp(-3*t))*(1-np.exp(-a))/2
                err.append(abs(attained-sharp))
                rows.append(dict(n=n,b1=b,tau=t,b3=a,prep=first,read=last,TV=TV,pred=goal,oriented=P[0,1],error=diff,
                        complete_movie_both_optimal_flanks=attained))
    # Site 1 is neutral, colors on 0,2,3 are a permutation of 0=A,1=B,2=neutral.
    for seq in permutations([0,1,2]):
        p=0.
        for donor in (1,2):
            if seq[donor]!=2:
                compatible=[v for v in permutations([0,1,2]) if v[0]==seq[0] and v[donor]==seq[donor]]
                assert compatible==[seq]
                p+=.5*.30*(.5 if seq[0]==2 else 1.)
        reveal.append(p);err.append(abs(p-.15))
    write('endpoint.csv',rows)
    return dict(rows=len(rows),max_error=max(err),realized_reveals=reveal)
S=list(permutations(range(3)));C=np.array(S)
visible=np.argmin(C,axis=1)
sign=np.array([(-1)**sum(row[j]>row[i] for i in range(3) for j in range(i)) for row in S])
@lru_cache(None)
def move(rho,nu,d):
    return transport(S,3,mid(3,rho,nu,d,0,1,2))
def words(rho,nu,dt):
    # Direct labelled chain. Each prefix expands to three possible new visible colors.
    prob=np.eye(6)[:1]
    for d in dt:
        prob=prob@move(rho,nu,float(d)).T
        prob=np.stack([prob*(visible==i) for i in range(3)],axis=1).reshape(-1,6)
    return np.column_stack([prob[:,sign==1].sum(1),prob[:,sign==-1].sum(1)])
def analytical(rho,nu,dt):
    path=np.array(list(product(range(3),repeat=len(dt))))
    sel=np.diff(np.c_[np.zeros(len(path)),path],axis=1)==0
    d=np.exp(-1.5*dt)
    x=np.exp(-3*(1-rho)*dt)
    p=np.prod(np.where(sel,(1+2*d)/3,2*(1-d)/3/2),axis=1)
    b=np.prod(np.where(sel,(x+2*d)/(1+2*d),(x-d)/(1-d)),axis=1)*np.exp(-(nu-1)*dt.sum())
    return p,b
def mix(rho,nu,rho2,nu2,dt):
    d=np.exp(-1.5*dt)
    x=np.exp(-3*(1-rho)*dt);y=np.exp(-3*(1-rho2)*dt)
    c=2*d*d/((1+2*d)*(1-d))
    return np.prod(x*y+c*(1-x)*(1-y))*np.exp(-(nu+nu2-2)*dt.sum())
def statistics(p,a,b):
    A=p[:,None]*np.c_[1+a,1-a]/2
    B=p[:,None]*np.c_[1+b,1-b]/2
    h=.5*((np.sqrt(np.maximum(A,0))-np.sqrt(np.maximum(B,0)))**2).sum()
    c=-np.log1p(-h)
    return dict(TV=(p@abs(a-b))/2,H2=h,S=p@((a-b)**2),
        necessary=int(np.ceil(-.5*math.log(.36)/c)),sufficient=int(np.ceil(-math.log(.2)/c)))
def project(p,a,u):
    r=p@(a*u)/(p@(u*u));x=np.clip(r,0,1)
    return dict(unconstrained=r,amplitude=x,residual=p@((a-x*u)**2))
def D3():
    rows=[];errs=[]
    j=np.arange(80)
    for t,rho,nu in product([.5,1.,2.,4.],[.25,.5,.75,1.],[1.,1.6]):
        p=poisson.pmf(j,t);tail=poisson.sf(j[-1],t)
        assert tail<1e-15
        a=np.exp(-(nu-rho)*t)*(2*rho-1)**j
        b=np.exp(-nu*t)*(-1.)**j
        ex=statistics(p,a,b)
        val=np.exp(-2*(nu-1)*t)*(np.exp(-2*(1-rho)*(1+2*rho)*t)+np.exp(-2*t)-2*np.exp(-(2+rho)*t))
        unk=project(p,a,(-1.)**j)
        ref=np.exp(-2*(nu+rho-2*rho**2)*t)*(-np.expm1(-4*rho*rho*t))
        errs.extend([abs(unk['residual']-ref),abs(ex['S']-val),abs(unk['amplitude']-np.exp(-(nu+rho)*t))])
        rows.append(dict(tau=t,rho=rho,nu=nu,scheme='movie',**ex,**unk))
        for m in (1,2,4,6,0):
            dt=t*np.ones(m)/m if m else t*np.array([.25,.75])
            p,a=analytical(rho,nu,dt);_,b=analytical(0.,nu,dt)
            _,u=analytical(0.,0.,dt)
            A=words(rho,nu,dt);B=words(0.,nu,dt);U=words(0.,0.,dt)
            for Z,v in [(A,a),(B,b),(U,u)]:
                errs.extend([max(abs(Z.sum(1)-p)),max(abs(Z[:,0]-Z[:,1]-p*v))])
            ans=statistics(p,a,b)
            unk=project(p,a,u)
            ss=mix(rho,nu,rho,nu,dt);bb=mix(0.,nu,0.,nu,dt);ab=mix(rho,nu,0.,nu,dt)
            pu=mix(rho,nu,0.,0.,dt);uu=mix(0.,0.,0.,0.,dt)
            l=np.clip(pu/uu,0.,1.)
            errs.extend([abs(p@(a*a)-ss),abs(p@(b*b)-bb),abs(p@(a*b)-ab),
                abs(ans['S']-(ss+bb-2*ab)),abs(ans['TV']-abs(A-B).sum()/2),
                abs(unk['residual']-(ss+l*l*uu-2*l*pu))])
            if m==1:
                refend=(np.exp(-(nu+2-3*rho)*t)-np.exp(-(nu+2)*t))/2
                errs.append(abs(refend-ans['TV']))
            if m:
                d=np.exp(-1.5*dt[0])
                cross=np.log((3-d)/(1+d))/(3*dt[0])
                errs.append(abs(mix(cross,1.,cross,1.,dt[:1])-mix(0.,1.,0.,1.,dt[:1])))
            rows.append(dict(tau=t,rho=rho,nu=nu,scheme='m'+str(m) if m else 'unequal',
                     **ans,**unk,rhostar=cross if m else None))
    write('words.csv',rows)
    return dict(rows=len(rows),max_error=max(errs),nchecks=len(errs),tail=poisson.sf(79,4.))
def growth():
    mp.mp.dps=230
    rows=[]
    for t,rho in product((4,8,16,32,64,128),(.25,.5,.75)):
        tau=mp.mpf(t)
        inf=mp.exp(-2*(1-rho)*(1+2*rho)*tau)+mp.exp(-2*tau)-2*mp.exp(-(2+rho)*tau)
        for setting,des in [('movie',None),('end',[(tau,1)]),('equal2',[(tau/2,2)]),
                           ('unequal',[(1,1),(tau-1,1)]),('m=t',[(1,t)]),('m=t^2',[(1/tau,t*t)])]:
            def R(r,p):
                a=mp.mpf(1)
                for interval,count in des:
                    d=mp.exp(-mp.mpf(1.5)*interval);x=mp.exp(-3*(1-r)*interval);y=mp.exp(-3*(1-p)*interval)
                    a*=(x*y+2*d*d*(1-x)*(1-y)/(1+2*d)/(1-d))**count
                return a
            S=inf if des is None else R(rho,rho)+R(0,0)-2*R(rho,0)
            assert S>0
            rows.append(dict(tau=t,rho=rho,scheme=setting,rate=float(-mp.log(S)/tau),
                        log10_information=float(mp.log10(S)),movie_gain_log10=float(mp.log10(inf/S))))
    write('growth.csv',rows)
if __name__=='__main__':
    a=D1();b=D3();growth();report=dict(D1=a,D3=b)
    print(report)
    (out/'summary.json').write_text(json.dumps(report,indent=2,default=lambda x:x.item())+'\n')
    assert max(a['max_error'],b['max_error'])<1.e-12

