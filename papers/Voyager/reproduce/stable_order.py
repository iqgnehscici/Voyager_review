"""Post-replay independent calculation of the temporal projection check.

Rebuild the two oriented-pair generators directly from permutation events.
Evaluate the defect of one near-identity transition divided by retention p,
then compound and compress in both orders. No input table is used to compute
a matrix. The optional historical file supplies the separate 720-state
trace for comparison and labels failures of the original order check.
"""
from itertools import combinations
from pathlib import Path
import argparse
import csv
import sys
import numpy as np

HOSTS=[('split','01 13 02 23 12 14 24 25','31 20 45'),
       ('cross','01 05 02 03 12 25 24','05 23 41')]
CLOCKS=('constant','exp','gamma.5','gamma2','gamma4','uniform')


def wedge(B):
    i,j=np.array(list(combinations(range(B.shape[0]),2))).T
    a,b=np.array(list(combinations(range(B.shape[1]),2))).T
    return B[i[:,None],a]*B[j[:,None],b]-B[i[:,None],b]*B[j[:,None],a]


def generator(e,replace):
    events=e.split()
    if replace:
        events=[s for s in events if s not in ('01','02','12')]+['012','021']
    D=np.zeros((15,15))
    for s in events:
        m=np.arange(6)
        c=list(map(int,s))
        m[c]=c[1:]+c[:1]
        D+=np.eye(15)-wedge(np.eye(6)[:,m])
    if not np.array_equal(D,D.T):
        raise ValueError('check the reverse events')
    a,V=np.linalg.eigh(D)
    if a.min()<-1.e-12 or np.max(abs(D-(V*a)@V.T))>2.e-12:
        raise ArithmeticError('bad spectrum')
    return a,V


def projectors(view):
    dens={'all':'0 1 2 3 4 5','P':'01 23 45','Q':view,'two':'0123 45'}
    for tag,label in dens.items():
        cells=label.split()
        B=np.zeros((6,len(cells)))
        for i,c in enumerate(cells):
            B[list(map(int,c)),i]=1/np.sqrt(len(c))
        Z=wedge(B)
        if np.max(abs(Z.T@Z-np.eye(Z.shape[1])))>2.e-15:
            raise ArithmeticError('bad isometry')
        yield tag,Z


def defect(x,p,kind):
    z=.8*p*x
    if kind=='constant':
        l=-z
    elif kind=='exp':
        l=-np.log1p(z)
    elif kind.startswith('gamma'):
        a=float(kind[5:])
        l=-a*np.log1p(z/a)
    elif kind=='uniform':
        # log of exp(-z)*sinh(z/4)/(z/4). Use log1p when z is small.
        v=z*.25
        r=v*v
        corr=r*(1/6+r*(1/120+r*(1/5040+r*(1/362880+r/39916800))))
        large=abs(v)>.05
        corr[large]=np.sinh(v[large])/v[large]-1
        l=-z+np.log1p(corr)
    else:
        raise ValueError(kind)
    return -np.expm1(l)/p


def schur(W,Z,p):
    # Gram form supplied in the independent review. No division by 1-p.
    if Z.shape[0]==Z.shape[1] or p==1:
        return np.zeros((Z.shape[1],Z.shape[1]))
    Q=np.linalg.qr(Z,mode='complete')[0][:,Z.shape[1]:]
    D=Z.T@W@Z
    A=np.eye(len(D))+(1-p)*D
    B=Z.T@W@Q
    Y=np.linalg.solve(A,B)
    S=np.eye(Q.shape[1])+(1-p)*Q.T@W@Q-(1-p)**2*(B.T@Y)
    C=np.linalg.cholesky((S+S.T)/2)
    factor=np.linalg.solve(C,Y.T)
    return (1-p)*(factor.T@factor)


def cases():
    for host,edges,view in HOSTS:
        spectra=[generator(edges,b) for b in (False,True)]
        cameras=list(projectors(view))
        for j in range(19):
            p=2.**(-j)
            for clock in CLOCKS:
                parts=[]
                for a,V in spectra:
                    d=defect(a,p,clock)
                    W=(V*d)@V.T
                    loss=(V*(d/(1+(1-p)*d)))@V.T
                    parts.append((W,loss))
                for key,Z in cameras:
                    minimum=[]
                    norms=[]
                    traces=[]
                    gram_errors=[]
                    for W,loss in parts:
                        D=Z.T@W@Z
                        approximate=np.linalg.solve(np.eye(len(D))+(1-p)*D,D)
                        exact=Z.T@loss@Z
                        delta=approximate-exact
                        gram_errors.append(np.linalg.norm(delta-schur(W,Z,p),ord='fro'))
                        minimum.append(np.linalg.eigvalsh((delta+delta.T)/2)[0])
                        norms.append(np.linalg.norm(delta,ord='fro'))
                        traces.append(np.trace(exact))
                    yield dict(host=host,k=j,clock=clock,camera=key,
                               eig=min(minimum),norm_max=max(norms),X=traces[0]-traces[1],
                               schur_error=max(gram_errors))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compare',type=Path,help='path to an original rg_merges.csv')
    args=parser.parse_args()
    rows=list(cases())
    if len(rows)!=912:
        sys.exit('incomplete check')
    def index(x):
        return (x['host'],int(x['k']),x['clock'],x['camera'])
    if args.compare:
        with args.compare.open() as f:
            old={index(x):x for x in csv.DictReader(f)}
        if set(old)!={index(x) for x in rows}:
            sys.exit('comparison inventory changed')
        for r in rows:
            o=old[index(r)]
            r['err_720']=abs(float(o['perm'])-r['X'])
            r['old_eig']=float(o['eig'])
            r['old_miss']=int(r['old_eig'] < -1e-10)
    w=csv.DictWriter(sys.stdout,fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
    v=min(r['eig'] for r in rows)
    e=max((r.get('err_720',0) for r in rows),default=0)
    c=max(r['norm_max'] for r in rows if r['camera']=='all')
    b=max(r['schur_error'] for r in rows)
    print('cases',len(rows),'minimum',v,'Gram comparison',b,'full-view max Frobenius residual',c,
          '720 comparison',e if args.compare else 'not requested',
          'original misses',sum(r['old_miss'] for r in rows) if args.compare else 'not requested',
          file=sys.stderr)
    if v < -1e-10 or c>1e-10 or e>1e-9 or b>1e-11:
        sys.exit('check order or trace residuals')


if __name__=='__main__':
    main()
