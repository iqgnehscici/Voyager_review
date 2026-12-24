"""Prospective within-model validation. The predict task has no joint propagation.
Run 'predict' and commit its hashes before 'test'. See protocol/02_graphs.md.
"""
import sys,hashlib,csv,json
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.linalg import solve
from exchange import pairs,basis,lift,lap,incidence,generator,act
from itertools import product
F=[(0,1,2),(0,1,3)]
s0,s1,s2=.8,1.,4.
names=['S15','S60','S100','D50','D15']
fractions=np.array([[.15,0],[.6,0],[1,0],[.5,.5],[.15,.75]])
def digest():return hashlib.sha256()
def hashfile(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def graph(n,f,r):
    rng=np.random.default_rng([940213,n,f,r])
    u,v=pairs(n)
    present=incidence(n,F).sum(1)>0
    for a in range(4,n):
        present|=(v==a)&(u==rng.integers(a))
    present|=rng.random(len(u))<.14
    return present*(2.**rng.uniform(-2.,2.,len(u)) if f else np.ones(len(u)))
def position(b):
    k=np.eye(3,dtype=np.float64)[b]
    count=k.sum(axis=1)
    x,y,z=(k/count[:,None,:]).transpose(2,0,1)
    a,c=x-z,y-z
    u,v=pairs(b.shape[1])
    return (a[:,u]*c[:,v]-a[:,v]*c[:,u])*np.sqrt(count.prod(1)/b.shape[1])[:,None]
@lru_cache(maxsize=1)
def bins(n):
    b=np.array([(0,)+q for q in product(range(3),repeat=n-1) if 1 in q and 2 in q and q.index(1)<q.index(2)],np.int8)
    assert len(b)==(3**n-3*2**n+3)//6
    return b
def generate():
    for n in range(8,13):
        for f,r in product(range(2),range(12)):
            yield n,f,r
def stem(n,f,r):return f'n{n}_f{f}_{r:02}'
def classify(n,w,Z):
    A=lift(lap(n,w));U=basis(n,F)
    I=np.eye(len(A));Lmax=np.linalg.eigvalsh(A)[-1]
    c0,c1,c2=[Z@solve(s*I+A,U,assume_a='pos') for s in (s0,s1,s2)]
    enough=abs(c0)>1e-11
    cmp1=c2[:,0]**2>4*c1[:,0]**2+1e-13
    cmp2=(c2**2>(1.+Lmax)*c1**2+1e-13).all(1)
    opposite=(c1[:,0]*c2[:,0]<0)&(abs(c1[:,0])>1e-11)&(abs(c2[:,0])>1e-11)
    same=(c1[:,0]*c2[:,0]>0)&(abs(c1[:,0])>1e-11)&(abs(c2[:,0])>1e-11)
    return np.column_stack((cmp1,cmp1&enough[:,0],cmp2,cmp2&enough.all(1),opposite,same,~enough[:,0],~enough.all(1)))
def dest():
    path=Path('results/cohort');path.mkdir(exist_ok=True,parents=True);return path
def output(name,rows):
    with (dest()/name).open('w') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader();wr.writerows(rows)
def predict():
    ar={};rows=[];last=0
    keys='one_neg one_joint multi_neg multi_joint sign_cross same_sign one_null multi_null'.split()
    for n,f,r in generate():
        if n!=last:
            Z=position(bins(n));last=n;print(n,Z.shape)
        w=graph(n,f,r)
        flags=classify(n,w,Z)
        ar[stem(n,f,r)]=np.packbits(flags,axis=0)
        rows.append(dict(n=n,f=f,r=r,total=len(Z),**dict(zip(keys,flags.sum(0)))))
    output('predictions.csv',rows)
    np.savez_compressed(dest()/'flags.npz',**ar)
    paths=['code/cohort.py','code/exchange.py','protocol/02_graphs.md','results/cohort/predictions.csv','results/cohort/flags.npz']
    (dest()/'pretest.sha256').write_text(''.join(f'{hashfile(x)}  {x}\n' for x in paths))
    print('probes',sum(row['total'] for row in rows),'one',sum(row['one_joint'] for row in rows),'multi',sum(row['multi_joint'] for row in rows))
def physical(n,w,g):
    G=generator(n,w,F,g,True)
    I=np.eye(G.shape[0])
    return np.array([act(G,I,'exp',s0), act(G,I,'sum',(s1,s2))])
def direct_feature(b):
    i,j=pairs(b.shape[1])
    p=np.eye(3)[b];k=(p/p.sum(1)[:,None,:])@p.transpose(0,2,1)
    return k.reshape(len(b),-1)
def matrix(n,diff):
    x,y=np.where(~np.eye(n,dtype=bool))
    m=np.zeros((n*n,n*n))
    # slots (end_1,start_1) and (end_2,start_2)
    m[x[:,None]*n+x,y[:,None]*n+y]=diff
    return m
def test():
    for line in (dest()/'pretest.sha256').read_text().splitlines():
        h,path=line.split();assert hashfile(path)==h
    ar=np.load(dest()/'flags.npz')
    last=0;rows=[];discrepancies=[];sample=[];tiny=1e-12
    for n,f,r in generate():
        if n!=last:
            b=bins(n);V=direct_feature(b);last=n;Z=position(b)
            print('n,detectors',n,len(b))
        flags=np.unpackbits(ar[stem(n,f,r)],axis=0,count=len(b)).astype(bool)
        w=graph(n,f,r)
        gmax=np.where(incidence(n,F),w[:,None],np.inf).min(0)
        base=physical(n,w,0*gmax)
        A=lift(lap(n,w));u=basis(n,F)
        answers=[]
        for k,g in enumerate(fractions*gmax):
            j=0 if k<3 else 2
            joint=flags[:,j+1]
            raw=physical(n,w,g)-base
            x,y=[np.einsum('bi,bi->b',V@matrix(n,o),V) for o in raw]
            answers.append((x,y))
            if k in (2,3):
                H=A-6*(u*g)@u.T; I=np.eye(len(A))
                iz=np.linspace(0,len(b)-1,num=19,dtype=int);zz=Z[iz]
                def proj(M):
                    a=solve(s0*I+M,s0*zz.T,assume_a='pos')
                    p=solve(s1*I+M,s1*zz.T,assume_a='pos')
                    c=solve(s2*I+M,s2*p,assume_a='pos')
                    return np.array([(zz.T*l).sum(0) for l in (a,c)])
                actual=np.array([x[iz],y[iz]])
                diff=proj(H)-proj(A)-actual
                discrepancies.append(float(np.max(abs(diff))))
                for idx,v,w0 in zip(iz,actual.T,diff.T):
                    sample.append([n,f,r,names[k],idx,''.join(map(str,b[idx])),*v,*w0])
            neg=flags[:,j];two=(x>tiny)&(y< -tiny);wrong=(x< -tiny)|(y>tiny)
            rows.append(dict(n=n,f=f,r=r,kind=names[k],N=len(b),neg_claim=neg.sum(),joint=joint.sum(),
                  neg_miss=np.count_nonzero(neg&(y>tiny)),neg_near_zero=np.count_nonzero(neg&(abs(y)<=tiny)),
                  joint_miss=np.count_nonzero(joint&wrong),joint_ok=np.count_nonzero(joint&two),
                  joint_unresolved=np.count_nonzero(joint&~wrong&~two),neg_observed=(y< -tiny).sum(),
                  joint_observed=two.sum(),nonzero_exp=(x>tiny).sum(),exp_negative=(x< -tiny).sum(),
                  rise_only=np.count_nonzero((~flags[:,4])&two),large_neg=(y< -1e-5).sum(),
                  best_both=float(np.max(np.minimum(x,-y))),best_neg=float(y.min())))
    output('checked.csv',rows)
    with (dest()/'independent.csv').open('w') as f:
        w0=csv.writer(f);w0.writerow('n f r kind idx bins primary secondary error_primary error_secondary'.split());w0.writerows(sample)
    def agg(rows):
        result={k:int(sum(x[k] for x in rows)) for k in list(rows[0])[4:-2]}
        result.update(median_coverage=float(np.median([x['joint']/x['N'] for x in rows])),
            fraction=result['joint']/result['N'],recall=result['joint_ok']/max(1,result['joint_observed']))
        return result
    sums={t:agg([x for x in rows if x['kind']==t]) for t in names}
    out=dict(total=agg(rows),max_disagreement=max(discrepancies),by_arm=sums,by_family={str(f):{t:agg([x for x in rows if x['kind']==t and x['f']==f]) for t in names} for f in (0,1)})
    print('total',out['total'],'worst error',max(discrepancies))
    (dest()/'summary.json').write_text(json.dumps(out,indent=2)+'\n')
    assert max(discrepancies)<1.e-12 and out['total']['neg_miss']+out['total']['joint_miss']+out['total']['exp_negative']==0
if __name__=='__main__':{'predict':predict,'test':test}[sys.argv[1]]()
