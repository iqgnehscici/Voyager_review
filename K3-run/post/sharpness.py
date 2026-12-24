"""Order-level sharpness for one species. Supplementary counterexample, never a prediction.
Only uses cell counts in results/endpoint-bound and the published projected point ratio to
illustrate why fitting one ratio is not a test of both totals. Uses NumPy + standard library.
"""
import csv,json,math,sys,itertools
from pathlib import Path
from fractions import Fraction as F
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from verify_panel import star,same
dest=Path('results/sharpness')
def construction(m,r,a):
    m=np.asarray(m,dtype=int)
    n=int(m.sum());B=len(m)
    assert 1<=r<=m.min() and 1<=a<B
    cell=np.repeat(np.arange(B),m)
    mobile=np.arange(n)-np.repeat(np.cumsum(m)-m,m)<r
    # Scores for bit zero and bit one, respectively. Fixed sites stay at four and one.
    left=cell<a
    lo=np.where(mobile,np.where(left,0,5),np.where(left,4,1))
    hi=np.where(mobile,np.where(left,3,2),np.where(left,4,1))
    assert np.all(np.bincount(cell[lo!=hi],minlength=B)==r)
    return cell,lo,hi
def direct(cell,p,q):
    # Stable order by site ID. Each comparison uses its own initial cells.
    def ranks(y):return np.argsort(np.argsort(y,kind='stable'))
    u,v=ranks(p),ranks(q)
    a,b=np.triu_indices(len(p),1)
    frozen=cell[a]==cell[b]
    flip=(u[a]<u[b])!=(v[a]<v[b])
    z=np.zeros(cell.max()+1,np.int64)
    np.add.at(z,cell,u-v)
    return int(z@z),int(np.sum(flip&~frozen))
def extremes(m,r,a,lam):
    cell,lo,hi=construction(m,r,a)
    n=int(m.sum());B=len(m)
    w,k=direct(cell,lo,hi)
    diff=r*(m[:,None]+m[None,:]-r)
    # Only between-side edges involving an active endpoint change.
    change=np.r_[-diff[:a,a:].sum(1),diff[a:,:a].sum(1)]
    assert int(diff[:a,a:].sum())==k and int(change@change)==w
    np.fill_diagonal(diff,0)
    L=np.diag(diff.sum(1))-diff
    eigen=np.linalg.eigvalsh(L)[-1]/(n*lam)
    ceiling=(r+B*r*(m.max()-r)/n)/lam
    ratio=w/(n*lam*k)
    assert ratio<=eigen+1e-10 and eigen<=ceiling+1e-10
    return w/(2*n*n),lam*k/(2*n),ratio,eigen,ceiling

def polynomial(m,r,a,lam):
    """Fourier coefficients on signs. Return coefficients of expected W,D in x=t^2."""
    cell,lo,hi=construction(m,r,a)
    n=len(cell);B=len(m)
    i,j=np.triu_indices(n,1)
    ok=cell[i]!=cell[j]
    i,j=i[ok],j[ok]
    # Bit 1 gives the second score. On a tie the smaller ID is earlier.
    h00,h01,h10,h11=[(p[i]>q[j]).astype(np.int64) for p,q in [(lo,lo),(lo,hi),(hi,lo),(hi,hi)]]
    h=h00+h01+h10+h11
    u=h10+h11-h00-h01
    v=h01+h11-h00-h10
    c=h11+h00-h10-h01
    linear=np.zeros((n,B),dtype=np.int64)
    incident=linear.copy()
    for idx,k in ((i,u),(j,v)):
        np.add.at(linear,(idx,cell[i]),k)
        np.add.at(linear,(idx,cell[j]),-k)
        np.add.at(incident,(idx,cell[i]),c)
        np.add.at(incident,(idx,cell[j]),-c)
    U=int((linear**2).sum());V=int((linear.sum(0)**2).sum())
    T=2*int(c@c);S=int((incident**2).sum())-2*T
    D=[int(h@(4-h)),int(c@(4-2*h)),-int(c@c)]
    return [[F(b,8*n*n) for b in [U+T,V-U+S,-T-S]],[F(b,8*n)*lam for b in D]]

def val(coef,t):
    return sum(c*t**j for j,c in enumerate(coef))
def checks():
    tests=0
    for B in range(2,10):
        for k in range(1,10):
            m=np.full(B,k)
            for r in range(1,k+1):
                for a in range(1,B):
                    w,d,ratio,eigen,upper=extremes(m,r,a,1.)
                    same([ratio,eigen,upper],[2*r-r*r/k]*3)
                    A,H=polynomial(m,r,a,F(1))
                    assert sum(A)/sum(H)==F(2*r*k-r*r,k)
                    tests+=1
    print('Exact balanced constructions verified',tests,flush=True)
    enumerated=0
    for m,r,a in [(np.array([3,4,2]),1,1),(np.array([2,3,4]),2,2),(np.array([3,1,2,2]),1,2)]:
        lam=F(round(1e6*star(m)),10**6)
        co=polynomial(m,r,a,lam)
        cell,lo,hi=construction(m,r,a)
        mob=np.flatnonzero(hi!=lo);h=len(mob);n=len(lo)
        states=list(itertools.product([0,1],repeat=h))
        y=[]
        for s in states:
            out=lo.copy()
            out[mob]=np.where(s,hi[mob],lo[mob])
            y.append(out)
        for t in [F(0),F(1,5),F(1,2),F(9,10),F(1)]:
            def prob(s):
                return sum(p**sum(s)*(1-p)**(h-sum(s))for p in ((1-t)/2,(1+t)/2))/2
            p=list(map(prob,states))
            assert sum(p)==1
            W=D=F(0)
            for i,j in itertools.combinations(range(len(y)),2):
                w,k=direct(cell,y[i],y[j])
                W+=2*p[i]*p[j]*F(w,n*n)
                D+=2*p[i]*p[j]*lam*F(k,n)
            assert W==val(co[0],t*t)and D==val(co[1],t*t)
            enumerated+=1
    print('Exact checks by enumeration of all two-launch outcomes',enumerated,flush=True)
def files(rows,name,write):
    if write:
        dest.mkdir(exist_ok=True,parents=True)
        with (dest/name).open('w',newline='',encoding='utf-8')as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader();w.writerows(rows)
    with (dest/name).open(encoding='utf8',newline='')as f:expected=list(csv.DictReader(f))
    assert len(rows)==len(expected)
    for row,rec in zip(rows,expected):
        for k,v in row.items():
            if isinstance(v,float):same(float(rec[k]),v)
            else:assert rec[k]==str(v)
def run(tag,write):
    data=json.loads((Path('results/endpoint-bound')/(tag+'-counts.json')).read_text())
    m=np.array(data).sum(1)//10
    assert m.shape==(80,27) and np.all(m>=4)
    rows=[];A=[F(0)]*3;H=[F(0)]*3
    for i,counts in enumerate(m):
        lam=F(int(round(1e6*star(counts))),10**6)
        w,d,ratio,op,cap=extremes(counts,1,13,float(lam))
        f,g=polynomial(counts,1,13,lam)
        assert f[0]<=g[0] and g[0]>0 and g[0]+g[1]+g[2]>0
        same([w,d],[float(sum(f)),float(sum(g))])
        rows.append(dict(id=i,n=int(counts.sum()),lambda_score=float(lam),private_Xi=float(f[0]/g[0]),
            shared_W=w,shared_D=d,shared_Xi=ratio,union_operator=op,algebraic_ceiling=cap))
        A=[p+q/80 for p,q in zip(A,f)]
        H=[p+q/80 for p,q in zip(H,g)]
    files(rows,tag+'-starts.csv',write)
    target,=[q for q in json.loads((Path('results')/tag/'test/limits.json').read_text())['limits'] if q['view']=='group']
    limits=dict(tag=tag,private_Xi=float(A[0]/H[0]),shared_Xi=float(sum(A)/sum(H)),
        smallest_shared_Xi=min(q['shared_Xi'] for q in rows),union_op=max(q['union_operator']for q in rows),
        coarse_bound=max(q['algebraic_ceiling']for q in rows),original_ceiling=target['a1'])
    if tag=='HS58':
        # Deliberately match the observed ratio to illustrate nonidentifiability. No validation claim.
        theta=F(str(target['Xi']))
        lo,hi=F(0),F(1)
        def diff(x):return val(A,x)-theta*val(H,x)
        assert diff(lo)<0<diff(hi)
        for _ in range(72):
            t=(lo+hi)/2
            if diff(t)>0:hi=t
            else:lo=t
        w=float(val(A,lo));d=float(val(H,lo))
        same(w/d,float(theta))
        limits.update(fitted_to_ratio=float(theta),gate=math.sqrt(float(lo)),W=w,D=d)
    files([limits],tag+'.csv',write)
    print(limits,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions.')
    checks()
    for tag in ('HS58','HS55'):run(tag,'write'in sys.argv)
