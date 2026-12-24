"""T41. One transfer table and independent banks. Exact one-sided primary limits."""
from trimer_grid import *
from scipy.stats import beta,t
import hashlib
ALPHA=.05/12
def measures(z,n):
    K=np.zeros((len(z),3,3),np.int64)
    K[:,:2,:2]=z.reshape(-1,2,2)
    K[:,2,:2]=n-K[:,:2,:2].sum(axis=1)
    K[:,:,2]=n-K[:,:,:2].sum(axis=2)
    assert (K>=0).all() and (K.sum(1)==n).all() and (K.sum(2)==n).all()
    d=np.diagonal(K,0,1,2);D=3*n-d.sum(axis=1)
    A=3*(d*d).sum(axis=1)-d.sum(axis=1)**2
    c=np.arange(3)
    j=(K[:,(c+1)%3,c]-K[:,c,(c+1)%3]).sum(axis=1)
    assert (j%3==0).all()
    return D,j*j/6,A
def signals(h,r,y):
    base=dict(id=h['id'],**{k:v for k,v in h.items() if k!='id'},code=r)
    D,J,A=y
    d=h['m']
    for label,x in [('D',D),('J2',J),('A',A)]:
        base[label]=x.mean();base[label+'_se']=x.std(ddof=1)/math.sqrt(len(x))
        base[label+'_over_m']=x.mean()/d
    base['pred_D']=2*h['n']*(-math.expm1(-(3 if r=='c' else 2)*h['x']))
    return base
def classify(h,z,scale):
    d=h['m']*scale
    D,J,A=z
    a=J<=d**.25;b=A<=2*d**.25
    y=a.astype(int)-b.astype(int)
    v=h['u']
    z=dict(**h,scale=scale,p_min=(y==-1).mean(),p_zero=(y==0).mean(),p_plus=(y==1).mean(),
            p_smallJ=a.mean(),p_smallA=b.mean(),p_both=(a&b).mean(),
            endpoints=(y!=0).mean(),nominal_error=abs(scale-1))
    if v in [-1,0,1] and h['theta']==0:
        n=len(y);k=int((y==v).sum())
        lo=beta.ppf(ALPHA,k,n-k+1) if k>0 else 0.
        z.update(correct=k,rate=k/n,lower=lo)
        if h['l']==768 and h['time'] in (1,2) and scale==1:
            z.update(primary=True,passed=lo>.75)
    return z
def repeat(h,out):
    C,D,E=[z[1] for z in out]
    a,b=np.split(D,2)[0],np.split(E,2)[1]
    s=a.reshape(32,-1).mean(1);r=b.reshape(32,-1).mean(1)
    def ratio(d,e):return (e-d)/(e+d) if e+d else None
    def indiv(j,c):return 1-3*j/c if c else None
    q=dict(**h,paired=ratio(D.mean(),E.mean()),single=indiv(D.mean(),C.mean()),pooled=ratio(a.mean(),b.mean()))
    bad=int((r+s==0).sum());q.update(zero_denominators=bad)
    primary=h['l']==768 and h['time']==1 and h['theta'] in (0,.5) and h['u'] in (-.5,0,.5)
    if not bad:
        v=(r-s)/(r+s)
        se=v.std(ddof=1)/math.sqrt(32)
        rad=t.ppf(1-ALPHA/2,31)*se
        l=v.mean()-rad;u=v.mean()+rad
        direct=2*math.sqrt(b.mean()**2*a.var(ddof=1)+a.mean()**2*b.var(ddof=1))/((a.mean()+b.mean())**2*math.sqrt(len(a)))
        q.update(point=v.mean(),se=se,lower=l,upper=u,delta_se=direct)
    if primary:q.update(primary=True,passed=bool(not bad and l>h['u']-.08 and u<h['u']+.08))
    return q
def score():
    p=ROOT/'build'/'trimer_paths.bin'
    z=np.memmap(p,dtype='<i4',mode='r').reshape(-1,3,4)
    outcomes=[];ratios=[];mom=[];offset=0
    for h in settings():
        a=z[offset:offset+h['N']];offset+=h['N']
        assert len(a)==h['N']
        y=[measures(a[:,r],h['n']) for r in range(3)]
        for s,q in zip('cde',y):mom.append(signals(h,s,q))
        for factor in [1.,.95,1.05]:
            outcomes.append(classify(h,y[1],factor))
        ratios.append(repeat(h,y))
    assert offset==len(z)
    table('moments_mc',mom);table('classification',outcomes);table('signed',ratios)
    ret=[r for r in outcomes+ratios if r.get('primary')]
    assert len(ret)==12
    for r in ret:print(r)
    put('decision',dict(N=offset,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),alpha=ALPHA,
                        passed=sum(int(r['passed']) for r in ret),primary=ret))
if __name__=='__main__':score()
