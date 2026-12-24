"""Post-result block velocity bounds. No new observations or re-estimation of any limit.
python post/block_bound.py            # verify the stored outputs from original decisions
python post/block_bound.py write      # produce the numerical tables in a working copy
The fourth root used in each bound is rounded UP, using integer comparisons only.
"""
from pathlib import Path
from fractions import Fraction as F
import csv,json,math,sys
import numpy as np
root=Path('results/block-velocities')

def upper_root(x,grid=10**11):
    low,high=0,grid
    assert 0<x<1
    while high-low>1:
        mid=(high+low)//2
        if mid**4*x.denominator>=x.numerator*grid**4:high=mid
        else:low=mid
    assert F(low,grid)**4<x<=F(high,grid)**4
    return F(high,grid)

def constants(M,q):
    assert q%3==0 and q>=3 and M>=4
    b=F(1,M-1); D=q*(M-1)-3
    h=upper_root(F(q*(q+2),D*(D+2)))
    lim=(b*b,b**3+b*(q+2)/D,(b+h)**4)
    positive=max(lim)
    assert positive<=b
    return dict(M=M,q=q,D=D,b=b,root4=h,degree2=lim[0],degree3=lim[1],degree4plus=lim[2],
                positive=positive,C=1+max(b,(M-1)*positive))

def consequences(tag):
    size=tag=='HS4700'
    N=4700 if size else 2000
    M=N//10
    # The group counts depend only on the initial coordinates, independently of local pack assignment.
    m=json.loads((Path('results/endpoint-bound')/(tag+'-counts.json')).read_text())
    assert len(m)==(16 if size else 80)
    rho=F(0)
    for a,b in m:
        assert len(a)==len(b)==(64 if size else 27)
        assert sum(a)+sum(b)==N
        g=[(u+v)//10 for u,v in zip(a,b)]
        assert min(g)>=4 and sum(g)<=M
        rho=max(rho,F(max(g),sum(g)))
    u=constants(M,30)
    v=constants(M-1,30)
    c1=u['C']/(1-u['b'])
    # Use lambda >= 1 to avoid any numerical eigenvalue rounding in the new ceiling.
    c2=2*v['C']*rho
    a=c1+c2
    d=Path('results')/tag/('size' if size else 'test')
    r,=[e for e in json.loads((d/'limits.json').read_text())['limits']if e['view']=='group']
    lower=F(str(r['lower']))
    result=dict(tag=tag,N=N,full_blocks=M,largest_cell_share=rho,first=c1,second=c2,ceiling=a,
        lower_ratio=lower,minimum_error=max(F(0),(lower-a)/(lower+a)))
    if not size:
        # The pointwise moment bound applies without the independence needed by a hypergeometric test.
        mom=json.loads((Path('results')/tag/'quartets/test/MD.json').read_text())['within_effect']
        assert mom['alpha']==.005
        block=constants(N//20,60)
        cap=block['b']/4
        lc=F(str(mom['lower_positive_covariance']))
        result.update(covariance_ceiling=cap,lower_cov=lc,excess=lc-cap,
                      forced_shared_fraction=max(F(0),(lc-cap)/(F(1,4)-cap)))
    return result

def moment_matrix(M,q,ell,k):
    """Separate low-degree audit via spherical moment contraction on H_ell(p)|p|^2a |w|^2d.
    Each column is a right polynomial. Row d is the coefficient of |w|^(2d).
    """
    D=q*(M-1)-3
    c=F(-1,M-1)
    A=[[F(0)for i in range(k+1)]for j in range(k+1)]
    for d in range(k+1):
        a=k-d
        for v in range(a+1):
            j=d+v
            term=F(math.comb(j,d),2**j*math.factorial(j)*math.prod(D+2*i for i in range(j)))
            term*=(-1)**j*c**(ell+2*(a-v))*(1-c*c)**v
            term*=math.prod(2*i*(2*i+2*ell+1) for i in range(a-v+1,a+1))
            term*=math.prod(2*i*(2*i+q-5) for i in range(1,d+1))
            for row in range(j+1):
                A[row][d]+=math.comb(j,row)*term
    return A

def validate():
    # The singleton cubic mode must give the established CGL largest centered eigenvalue.
    for M in (5,10,50,199,200,500,2000,4699,4700):
        actual=moment_matrix(M,3,1,1)[0][0]
        assert actual==F(5*M-3,3*(M-1)**3)
        assert moment_matrix(M,3,0,1)[0][0]==F(-1,M-1)
    checked=0
    for M,q in [(200,30),(199,30),(100,60),(470,30),(469,30)]:
        c=constants(M,q);b=c['b'];D=c['D']
        for ell in [0,1]:
            a=moment_matrix(M,q,ell,1)
            x=(3+2*ell)*(1-b*b)/D
            y=F(q-3,D)
            assert a==[[(-b)**ell*(b*b-x),-(-b)**ell*y],[-(-b)**ell*x,-(-b)**ell*y]]
        A=moment_matrix(M,q,0,1)
        assert (A[0][0]+b)*(A[1][1]+b)==A[0][1]*A[1][0]
        # Higher-degree symbolic moments are an implementation check. The all-degree argument is analytic.
        for m in range(1,17):
            for k in range(m//2+1):
                ell=m-2*k
                mat=moment_matrix(M,q,ell,k)
                eig=np.linalg.eigvals(np.array(mat,dtype=float))
                assert abs(eig.imag).max()<1.e-11
                assert max(eig.real)<=float(c['positive'])+1e-13 and min(eig.real)>=-float(b)-1e-13
                if m>=4:assert max(abs(eig))<=float(c['degree4plus'])+1.e-13
                checked+=1
    print('CGL linear energy and cubic checks passed. Polynomial sectors checked through degree 16:',checked,flush=True)

def write_table(path,rows,write):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    if write:
        root.mkdir(exist_ok=True,parents=True)
        with (root/path).open('w',encoding='utf8',newline='')as f:
            z=csv.DictWriter(f,fieldnames=keys);z.writeheader();z.writerows(rows)
    with (root/path).open(encoding='utf8',newline='')as f:saved=list(csv.DictReader(f))
    assert len(rows)==len(saved)
    for a,b in zip(rows,saved):
        for k in a:assert str(a[k])==b[k],(k,a[k],b[k])
def show(r):
    return {k:float(x) if isinstance(x,F)else x for k,x in r.items()}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled.')
    validate()
    produce='write'in sys.argv
    tags=[x for x in sys.argv[1:]if x.startswith('HS')]or ['HS58','HS55','HS4700']
    for tag in tags:
        row=consequences(tag)
        print(show(row),flush=True)
        write_table(tag+'-exact.csv',[row],produce)
        write_table(tag+'.csv',[show(row)],produce)
    rows=[constants(M,q)for M,q in [(200,30),(199,30),(100,60),(470,30),(469,30)]]
    write_table('constants-exact.csv',rows,produce)
    write_table('constants.csv',[show(r)for r in rows],produce)
