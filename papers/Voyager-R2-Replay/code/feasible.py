"""New cohort, locked after observing B. Precompute all predictions before test.
Use endpoint reduction on rectangular domains. Shared caps need a quartic minimum.
"""
from cohort import bins,position,pairs,incidence,hashfile,matrix,direct_feature
from exchange import *
from itertools import product
from pathlib import Path
import csv,json,sys
from scipy.linalg import solve
from numpy.polynomial import Polynomial as Pol
DIR=Path('results/feasible')
S=(.8,1.,4.)
EPS=1.e-13; TOL=1.e-12
def make(n,h,f,r):
    rng=np.random.default_rng([402269,n,h,f,r])
    a,b=pairs(n)
    faces=[(0,1,2),(0,1,3) if h else (3,4,5)]
    inc=incidence(n,faces)
    present=inc.sum(1)>0
    for j in range(1,n):present|=(b==j)&(a==rng.integers(j))
    present|=rng.random(len(a))<.14
    w=present*(np.exp2(rng.uniform(-2,2,len(a))) if f else np.ones(len(a)))
    caps=np.where(inc,w[:,None],np.inf).min(0)
    return faces,w,caps,w[0] if h else np.inf
def generate():
    yield from product(range(8,12),(0,1),(0,1),range(10))
def key(n,h,f,r):return f'{n}_{h}_{f}_{r}'
def observe(A,U,Z):
    out=[]
    for s in S:
        inv=solve(A+s*np.eye(len(A)),U,assume_a='pos')
        K=U.T@inv;out.append((Z@inv,(K+K.T)/2))
    return out
def numer(a,K):
    x,y=a.T
    return np.array([x*x,y*y,2*K[0,1]*x*y-K[1,1]*x*x-K[0,0]*y*y])
def profile(data,g):
    x,y=6*np.array(g)
    a,K=data
    return (np.array([x,y,x*y])@numer(a,K))/(1.-x*K[0,0]-y*K[1,1]+x*y*np.linalg.det(K))
def quarter(a1,a2,lo,hi,cap,idx):
    # T in [0,1]. Shifted numerator of D−EPS. Columns are powers of T.
    x=Pol([6*lo,6*(hi-lo)]);y=6*cap-x
    def single(data):
        a,K=data
        denominator=(1-K[0,0]*x-K[1,1]*y+np.linalg.det(K)*x*y)
        rows=[np.pad(p.coef,(0,3-len(p.coef))) for p in (x,y,x*y)]
        return numer(a[idx],K).T@np.array(rows),denominator
    N1,D1=single(a1);N2,D2=single(a2)
    def multiply(N,D):return np.stack([np.convolve(c,D.coef) for c in N])
    poly=multiply(N2,D1)-multiply(N1,D2)-EPS*(D1*D2).coef
    vals=[];where=[]
    for q in poly:
        p=Pol(q)
        roots=p.deriv().roots()
        loc=np.r_[0.,1.,[v.real for v in roots if abs(v.imag)<1e-6 and 0<v.real<1]]
        a0=p(loc)
        vals.append(a0.min());where.append(loc[a0.argmin()])
    return np.array(vals),np.array(where)
def certificate(n,faces,w,caps,cap,Z):
    A=lift(lap(n,w)); U=basis(n,faces)
    a0,a1,a2=observe(A,U,Z)
    ok=abs(a0[0])>1e-11;bound=1+np.linalg.eigvalsh(A)[-1]
    # B's cheap rules.
    old1=ok[:,0]&(a2[0][:,0]**2>4*a1[0][:,0]**2+EPS)
    old2=ok.all(1)&(a2[0]**2>bound*a1[0]**2+EPS).all(1)
    def D(g):return profile(a2,g)-profile(a1,g)
    x,y=caps
    one=ok[:,0]&(D([x,0])>EPS)
    axes=one&ok[:,1]&(D([0,y])>EPS)
    if cap<x+y-1e-14:
        lo,hi=cap-y,x
        verts=axes&(D([lo,y])>EPS)&(D([x,cap-x])>EPS)
        both=verts.copy()
        keep=np.nonzero(verts)[0]
        if len(keep):
            s,t=quarter(a1,a2,lo,hi,cap,keep)
            both[keep]=s>0
    else:
        verts=axes&(D([x,y])>EPS)
        both=verts
    return np.stack((old1,old2,one,axes,verts,both),axis=1)
def save(name,rows):
    with (DIR/name).open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
def adversarial():
    w=np.array([758,943,1057,44,2190,943,1057,44,2190,1042,1,2292,511,1329,500])/1000.
    F=[(0,1,2),(0,1,3)]
    Z=zdir([0,1,0,0,2,2])[None]
    L=lift(lap(6,w));U=basis(6,F);a,b,c=observe(L,U,Z)
    # constructed counterexample uses rates 1,2
    W=solve(L+2*np.eye(len(L)),U,assume_a='pos')
    c=(Z@W,U.T@W)
    def test(f):return float((profile(c,(f,.758-f))-profile(b,(f,.758-f)))[0])
    val,loc=quarter(b,c,0,.758,.758,np.array([0]))
    print('adversarial',test(0),test(.758),test(.379),'critical fraction',loc,'signed numerator',val)
    assert val[0]<0 and test(0)>1.e-9 and test(.758)>1.e-9 and test(.379)<-7.e-10
def predict():
    DIR.mkdir(exist_ok=True)
    adversarial()
    out=[];packed={}
    for n,h,f,r in generate():
        if h==f==r==0:Z=position(bins(n));print('n',n)
        flags=certificate(n,*make(n,h,f,r),Z)
        packed[key(n,h,f,r)]=np.packbits(flags,axis=0)
        out.append(dict(n=n,h=h,f=f,r=r,N=len(Z),**dict(zip('cheap1 cheap2 exact1 axes corners exact2'.split(),flags.sum(0)))))
    save('forecast.csv',out)
    np.savez_compressed(DIR/'forecast.npz',**packed)
    paths=['code/cohort.py','code/exchange.py','code/feasible.py','protocol/03_feasible.md',str(DIR/'forecast.csv'),str(DIR/'forecast.npz')]
    (DIR/'pretest.sha256').write_text(''.join(f'{hashfile(x)}  {x}\n' for x in paths))
    print('total views',sum(a['N'] for a in out),'single',sum(a['exact1'] for a in out),'double',sum(a['exact2'] for a in out),'corner discrepancy',sum(a['corners']-a['exact2'] for a in out))
def actual(n,w,F,g):
    G=generator(n,w,F,g,True);I=np.eye(G.shape[0])
    return np.stack([act(G,I,'exp',S[0]),act(G,I,'sum',S[1:])])
def test():
    for x in (DIR/'pretest.sha256').read_text().splitlines():
        h,file=x.split();assert hashfile(file)==h
    ar=np.load(DIR/'forecast.npz')
    rows=[];errors=[];graph_records=[]
    for n,shared,f,r in generate():
        if shared==f==r==0:
            b=bins(n);V=direct_feature(b);Z=position(b);print('testing',n)
        F,w,c,cap=make(n,shared,f,r)
        cheap1,cheap2,exact1,axes,corners,exact2=np.unpackbits(ar[key(n,shared,f,r)],axis=0,count=len(b)).astype(bool).T
        base=actual(n,w,F,np.zeros(2))
        settings=[('single15',(.15,0)),('single60',(.6,0)),('single100',(1,0)),
                  ('joint1575',(.15,.75)),('joint5050',(.5,.5)),('joint7515',(.75,.15)),
                  ('jointlimit',(min(1.,cap/sum(c)),)*2)]
        if not shared:settings.append(('jointcorner',(1.,1.)))
        seen=[]
        for k,(arm,p) in enumerate(settings):
            g=c*p
            duplicate=any(np.allclose(g,q,atol=1e-14,rtol=0) for q in seen)
            seen.append(g)
            conditional=actual(n,w,F,g)-base
            ex,ey=[np.einsum('bi,bi->b',V@matrix(n,mat),V) for mat in conditional]
            cheap,strong=(cheap1,exact1) if k<3 else (cheap2,exact2)
            yes=(ex>TOL)&(ey< -TOL);bad=(ex< -TOL)|(ey>TOL)
            if k==6:
                idx=np.linspace(0,len(b)-1,17,dtype=int)
                xx=excess(n,w,F,g,Z[idx].T,'exp',S[0]).diagonal()
                yy=excess(n,w,F,g,Z[idx].T,'sum',S[1:]).diagonal()
                errors.append(float(max(np.max(abs(ex[idx]-xx)),np.max(abs(ey[idx]-yy)))))
            row=dict(n=n,h=shared,f=f,r=r,arm=arm,dup=int(duplicate),kind=('single' if k<3 else ['independent','shared'][shared]),N=len(b),observed=yes.sum(),large=np.sum(yes&(np.minimum(ex,-ey)>1e-5)),biggest=np.max(np.minimum(ex,-ey)))
            for code,flag in [('cheap',cheap),('strong',strong)]:
                row[code+'_issued']=flag.sum()
                row[code+'_ok']=np.count_nonzero(flag&yes)
                row[code+'_wrong']=np.count_nonzero(flag&bad)
                row[code+'_tiny']=np.count_nonzero(flag&~bad&~yes)
            rows.append(row)
    save('tested.csv',rows)
    table={}
    for group in ('single','independent','shared'):
        a=[x for x in rows if x['kind']==group and x['dup']==0]
        t={k:int(sum(x[k] for x in a)) for k in a[0] if k in ('N','observed','large') or '_' in k}
        for v in ['cheap','strong']:
            t[v+'_coverage']=t[v+'_issued']/t['N']
            t[v+'_recall']=t[v+'_ok']/max(t['observed'],1)
        t['double_recall']=bool(t['strong_ok']>=2*t['cheap_ok'] and t['cheap_ok']>0)
        t['fold']=t['strong_ok']/max(t['cheap_ok'],1)
        table[group]=t
        for n,h,f,r in generate():
            sub=[x for x in a if (x['n'],x['h'],x['f'],x['r'])==(n,h,f,r)]
            if sub:
                den=sum(x['observed'] for x in sub)
                vals=[sum(x[c+'_ok'] for x in sub) for c in ('cheap','strong')]
                graph_records.append(dict(n=n,h=h,f=f,r=r,kind=group,seen=den,base=vals[0],new=vals[1],gain=(vals[1]-vals[0])/den if den else ''))
        gx=[x['gain'] for x in graph_records if x['kind']==group and x['seen']]
        t['graphs_nonzero']=len(gx);t['positive_changes']=int(np.sum(np.array(gx)>0));t['negative_changes']=int(np.sum(np.array(gx)<0))
        t['median_recall_gain']=float(np.median(gx))
        print(group,t)
    save('changes.csv',graph_records)
    table.update(max_error=max(errors),duplicate_rows=sum(x['dup'] for x in rows))
    (DIR/'report.json').write_text(json.dumps(table,indent=2)+'\n')
    assert table['max_error']<TOL and all(x['cheap_wrong']==x['strong_wrong']==0 for x in rows)
if __name__=='__main__':{'predict':predict,'test':test}[sys.argv[1]]()
