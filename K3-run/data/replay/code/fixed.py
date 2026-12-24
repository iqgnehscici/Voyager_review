"""T34. Integer enclosure for the finite A comparison plus B from an exact subset law.
Use c++ -std=c++20 -pthread -O3 code/fixed.cpp -o build/fixed first.
All float conversions are for display only. No floating-point trig tables.
"""
import sys,struct,subprocess,math,json,hashlib
from fractions import Fraction as F
from pathlib import Path
from math import isqrt, factorial
from boundary import offsets, route, certificate, OUT
from itertools import product
M=1<<60
BUILD=Path('build')
def atan(k):
    r=44
    return (sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(r)),
            F(1,(2*r+1)*k**(2*r+1)))
def roots(L):
    # Machin identity. arctan(1/k) has the alternating-remainder bound.
    a,ea=atan(5);b,eb=atan(239)
    pi=16*a-4*b;eps=16*ea+4*eb
    out=[]
    for t in range(L):
        # Reduce to [-pi,pi] and round the argument at 128 fractional bits.
        f=F(2*(t if t<=L//2 else t-L),L)
        x=F(round(f*pi*2**128),2**128)
        dx=abs(f)*eps+F(1,2**129)
        assert abs(x)<4
        # Exp(i*x) through degree 75. Each component is 1-Lipschitz.
        u=sum(F((-1)**j,factorial(2*j))*x**(2*j) for j in range(38))
        v=sum(F((-1)**j,factorial(2*j+1))*x**(2*j+1) for j in range(38))
        e=dx+F(4**76,factorial(76))
        y,z=round(u*2**120),round(v*2**120)
        assert e+F(1,2**121)<F(1,2**119)
        out.append((y,z))
    return out
def inputs(n,name):
    # floor((a+b sqrt(3))*2^54/18) exactly, including negative b
    s=1<<54
    def tile(a,b):
        v=isqrt(3*(b*s)**2)
        return (a*s+(v if b>=0 else -1-v))//18
    with name.open('w') as out:
        for h in (0,2):
            print(tile(4+h,4),tile(4+h,-2),tile(2-h,0),file=out)
        for x,y in roots(n+1):
            for j in range(1,n+1):
                for i in range(j+1):
                    # Physical coefficient errors below 0.501/M per component.
                    d=j*M
                    print((x*i+d//2)//d,(y*i+d//2)//d,file=out)
def states(n):
    for a,b,c,d in product(range(n+1),repeat=4):
        if max(a+b,a+c,b+d,c+d)<=n<=a+b+c+d:yield a,b,c,d
def up(x,p=10**60):
    # rational upper bound on sqrt(x)
    return F(isqrt(x.numerator*p*p//x.denominator)+1,p)
def pow_bound(a,k,side,p=10**80):
    # side=-1 gives a lower bound and +1 gives an upper bound
    def rd(x,d):return -side*((-side*x)//d)
    x=rd(a.numerator*p,a.denominator);b=p
    while k:
        if k&1:b=rd(b*x,p)
        x=rd(x*x,p);k//=2
    return F(b,p)
def bracket(n,path):
    n0,S,groups,orbits,dp,dq=map(int,Path(path+'.txt').read_text().split())
    assert n==n0 and S==sum(math.comb(n-j+4,4)*w for j,w in enumerate((1,1,1)))
    raw=Path(path+'.bin').read_bytes()
    assert len(raw)==16*S
    L=n+1
    # Per orbit: 1600/M. Normalized unit DFT per axis, roundoff <= 4/M:
    # 0.71/M coefficient norm * (1 + 1700/M), division truncation <= sqrt(2)/M.
    # After 4 axes the l2 multiplier is L^-2. Restrict to valid tables and clamp.
    e2=(1600+4*L**2*sum(up(F(1,L**i)) for i in range(4)))/M
    e=up(F(S))*e2
    delta=[e+F(v,M) for v in (dp,dq)]
    totals=[0,0];neg=[0,0];num=0;tv=0
    for a,b in struct.iter_unpack('=qq',raw):
        totals[0]+=max(a,0);totals[1]+=max(b,0)
        neg[0]+=max(-a,0);neg[1]+=max(-b,0)
        tv+=abs(max(a,0)-max(b,0))
        # Bound the norm before propagation. sqrt(2^140 w) is known to < one.
        x=isqrt(max(a,0)<<140);y=isqrt(max(b,0)<<140)
        num+=(abs(x-y)+1)**2
    hh=F(num,2*M*(1<<140))
    for k in range(2):
        assert abs(F(totals[k],M)-1)<=delta[k] and F(neg[k],M)<=e
    hmax=(up(hh)+up(delta[0]/2)+up(delta[1]/2))**2
    sha=hashlib.sha256(raw).hexdigest()
    record=dict(n=n,states=S,merged=groups,orbits=orbits,dropped_Q60=[dp,dq],
          digest=sha,clipped_Q60=neg,clamped_sum_Q60=totals,euclidean=float(e2),
          L1=[float(a) for a in delta],hat_H2=float(hh),hat_tv=float(F(tv,2*M)),H2_upper=float(hmax))
    if n==6:
        from restore_exact import pulse,flow
        from tuned_moments import margin
        from boundary import by_precision
        errs=[]
        for g in (0,1):
            v,d0=pulse(n,g);p=flow(v,n,margin(n,1));d=d0*factorial(n)**3
            hi=0;scale=1<<200
            for i,t in enumerate(states(n)):
                w=struct.unpack_from('=q',raw,16*i+g*8)[0]
                x,y=by_precision(*p.get(t,(0,0)),d,scale)
                hi+=max(abs(u-max(w,0)*(scale//M)) for u in (x,y))
            assert i+1==S
            assert F(hi,scale)<=delta[g]
            errs.append(float(F(hi,scale)))
        record['oracle_l1_upper']=errs
    else:
        assert n==57
        law,z=route(n,1,2,1,[offsets(n,h) for h in (0,2)])
        lo,hi,sc=certificate(law[0],law[1],z)
        HB=F(lo,8*sc)
        R=10**10
        eA=(1-up(1-pow_bound(1-hmax,2*R,-1)))/2
        eB=pow_bound(1-HB,R,1)/2
        record.update(releases=R,B_lower=float(HB),pe_A_lower=float(eA),pe_B_upper=float(eB),
                      separation=(eB<F(1,10)<eA),rational_bounds={
                          k:str(a) for k,a in [('H2_A_up',hmax),('H2_B_down',HB),('Pe_A_down',eA),('Pe_B_up',eB)]})
    print({k:v for k,v in record.items() if k!='rational_bounds'})
    (OUT/f'fixed{n}.json').write_text(json.dumps(record,indent=2)+'\n')
def run(n,threads):
    assert n in (6,57)
    prefix=str(BUILD/f'q{n}')
    if threads:
        source=Path(prefix+'.dat');inputs(n,source)
        subprocess.run([str(BUILD/'fixed'),str(n),str(threads),str(source),prefix],check=True)
    bracket(n,prefix)
if __name__=='__main__':
    OUT.mkdir(exist_ok=True,parents=True)
    run(int(sys.argv[1]),int(sys.argv[2]))

