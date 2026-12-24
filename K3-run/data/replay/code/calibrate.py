"""C2 and C3 of the parity protocol. Fixed data contract in protocol/04_parity.md."""
import numpy as np
from scipy.linalg import eigh
from scipy.stats import norm
from scipy.optimize import nnls
from exchange import pmats,states,full,lap
from parity import out,report,write
P=pmats(3)
sign=np.round(np.linalg.det(P))
changed=(states(3)[:,0]!=0)
y=sign*changed
u=np.array([0,1,-1])/np.sqrt(2)
cal=.20
times=np.array([.1,.4,.9])
def setup(lag,which=0):
    ref=np.array([[2.75,1.,1.],[2.75,1.,1.],[1.,1.,1.]])[which]
    g=np.array([1.,0.,1.])[which]
    return full(3,ref,[(0,1,2)],[g],'fixed',lag)
def diag(theta):
    S=np.tensordot(theta,P,1)
    S=(S+S.T)/2
    e,V=eigh(S)
    a=theta@sign
    return a,e,V
def forecast(theta,strict=False):
    a,e,V=diag(theta)
    if min(e)<=0 or a<=0:return np.full(3,np.nan)
    proj=(V.T@u)**2
    z=times/cal
    return (2/3)*(a**z-(e**z[:,None])@proj)
def fit(theta):
    a,e,V=diag(theta)
    if min(e)<=0 or a<=0:return False,np.full(4,np.nan),np.full(3,np.nan)
    L=-(V*np.log(e))@V.T/cal
    ex=-np.log(a)/(2*cal)
    rates=-L[np.triu_indices(3,1)]
    g=(rates.sum()-ex)/3
    pars=np.r_[rates-g,g]
    M=np.eye(4); M[:3,3]=1;M[3,:3]=1;M[3,3]=0
    p,res=nnls(M,np.r_[rates,ex])
    K=lap(3,p[:3]+p[3])
    ex2=p[:3].sum()
    lam,V=eigh(K)
    f=(2/3)*(np.exp(-2*ex2*times)-np.exp(-times[:,None]*lam)@(V.T@u)**2)
    return bool(min(pars)>=0),pars,f
def acc(q,n):
    # Sensitivities in the tangent space. Derivative along each outcome minus p.
    h=1.e-5
    g=np.stack([(forecast(q+h*d)-forecast(q-h*d))/(2*h) for d in np.eye(6)-q])
    return np.sqrt(((q@(g*g))-(q@g)**2)/n)
def C2():
    true={}
    for wi,name in enumerate(['test','swap','turn']):
        W=np.array([setup(t,wi)@y for t in times])
        pred=forecast(setup(.2,wi))
        assert max(abs(W-pred))<1.e-12
        true[name]=W
    rows=[];z=norm.ppf(1-.05/8) # four simultaneous intervals
    ctrl=np.sign([1,-1]);A=0;inv=0
    for seed in range(20):
        rng=np.random.default_rng([42622,seed])
        n=1200000
        q=rng.multinomial(n,setup(.20))/n
        p=forecast(q);sp=acc(q,n)
        ok,coefs,constr=fit(q)
        inv+=int(not ok)
        outrows={}
        for j in [1,0,2]:  # audit before either test draw
            N=[1000000,800000,1000000][j]
            x=rng.multinomial(N,setup(times[j]))/N
            wh=x@y;sh=np.sqrt((x@(y*y)-wh**2)/(N-1))
            sd=np.hypot(sh,sp[j]);diff=wh-p[j]
            dirs=np.sign(true['test'][j])
            zz=norm.ppf(.975) if j==1 else z
            outrows[j]=dict(seed=seed,phase='audit' if j==1 else 'test',time=times[j],n=N,ncal=n,
                true=true['test'][j],raw_feasible=int(ok),
                est02=coefs[0],est03=coefs[1],est23=coefs[2],g=coefs[3],constrained=constr[j],
                pred=p[j],se_pred=sp[j],pred_lo=p[j]-zz*sp[j],pred_hi=p[j]+zz*sp[j],
                measured=wh,se=sh,meas_lo=wh-zz*sh,meas_hi=wh+zz*sh,
                correct_pred=int(dirs*p[j]>zz*sp[j]),correct_read=int(dirs*wh>zz*sh),diff=diff,se_diff=sd,
                covered_diff=int(abs(diff)<=1.959963984541*sd))
        succ=all(outrows[j]['correct_pred']*outrows[j]['correct_read'] for j in [0,2])
        A+=int(succ)
        for j in [1,0,2]: rows.append(dict(**outrows[j],success=int(succ)))
    write('C2',rows)
    D=dict(order=times,controls=true,seed_success=A,total=20,goal=18,passed=bool(A>=18),invalid_raw=inv,constrained_fit='NNLS linearized rates',
           both=dict(summaries='arithmetic averages by lag; coverage at 95% marginal for differences'))
    for t in times:
        r=[x for x in rows if x['time']==t]
        D[str(t)]={k:float(np.mean([x[k] for x in r])) for k in ('pred','measured','constrained','se_pred','se','correct_pred','correct_read','covered_diff')}
    report('C2',D)
def C3():
    marks=['A','B','o']
    rows=[]
    for z,d in enumerate(states(3)):
        at=np.argsort(d)
        c=at[0]
        row=dict(at=''.join(marks[l] for l in at),sgn=sign[z],changed=int(c!=0))
        for name,probs in [('fair',[.40,.40]),('unbalanced',[.40,.30])]:
            P_reveal=0.
            for j in range(1,3):
                if at[j]!=2: # one nonneutral color enters site 1
                    P_reveal+=probs[j-1]*.5*(.5 if c==2 else 1)
                    # terminal position of two distinct marks fixes full permutation
                    candidates=[l for l in range(6) if np.argsort(states(3)[l])[0]==c and np.argsort(states(3)[l])[j]==at[j]]
                    assert candidates==[z]
            row[name]=P_reveal
        assert abs(row['fair']-.2)<1.e-15
        rows.append(row)
    write('C3_readout',rows)
    S=[]
    for j,arm in enumerate(['test','swap','turn']):
        for t in times:
            x=setup(t,j)
            a=np.array([r['unbalanced'] for r in rows])
            # Secondary stress, deliberately more errors on odd than even outcomes.
            S.append(dict(arm=arm,time=t,true=x@y,fair=x@(y*.2)/(x.sum()*.2),
                         unequal=x@(y*a)/(x@a),uniform02=x@(.96*y),odd_only02=x@(y*np.where(sign<0,.96,1.)),
                         even_only02=x@(y*np.where(sign>0,.96,1.))))
    write('C3_bias',S)
    report('C3',dict(fair_range=[.2,.2],unequal_range=[min(r['unbalanced'] for r in rows),max(r['unbalanced'] for r in rows)],
                 biased_sign_reversals={k:sum(d[k]*d['true']<0 for d in S) for k in list(S[0])[3:]},total=len(S)))
if __name__=='__main__':C2();C3()

