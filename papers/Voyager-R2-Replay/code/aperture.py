"""T50. Design-based risk, conditional on fixed pairs. Use reproduce.py aperture."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,product
import csv,json,math,ctypes as ct,sys
from functools import lru_cache
import numpy as np
DIR=Path("results/aperture")
DIR.mkdir(exist_ok=True)
QSET=(4,8,16,32,64,128)
M=64
def write(filename,rows):
    with (DIR/filename).open("w",newline="") as out:
        w=csv.DictWriter(out,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
def I2(x):return np.ascontiguousarray(x,dtype=np.int16)
def I4(x):return np.ascontiguousarray(x,dtype=np.int32)
def vec(dtype):return np.ctypeslib.ndpointer(dtype=dtype,flags=('C_CONTIGUOUS',))
dll=ct.CDLL(str(Path("build/aperture.so").resolve()))
dll.panels.argtypes=[ct.c_int]*3+[vec(np.int16)]*2+[vec(np.int32)]+[ct.c_int]*5+[vec(np.float64)]
dll.panels.restype=None
dll.spot.argtypes=[ct.c_int]*2+[vec(np.int32)]+[vec(np.int16)]*3+[ct.c_int]*2+[ct.c_double]
dll.spot.restype=ct.c_double

def geom(sizes):
    n=sum(sizes);u=sum(c*c for c in sizes);v=sum(c**3 for c in sizes)
    a=[(m*(n-m))**2 for m in sizes]
    h=F(sum(a),n**3)
    H=F(n*n*u-2*n*v+u*u,n**3)
    prob=[F(x,sum(a)) for x in a]
    assert sum(prob)==1 and h<=H<=2*h
    return H,h,prob
def groups(sizes):
    if 2*max(sizes)<=sum(sizes):return list(range(len(sizes)))
    return [-1 if j==sizes.index(max(sizes)) else 0 for j in range(len(sizes))]
def theory(sizes):
    # w0, its exact linear change per unit rho, and observed raw pairs per alternative.
    n=sum(sizes)
    gr=groups(sizes)
    H,h,_=geom(sizes)
    p=[F(m,n) for m in sizes];p2=sum(x*x for x in p)
    A=B=M=C=0
    for i,x in enumerate(sizes):
        if gr[i]<0:continue
        for j,y in enumerate(sizes):
            if gr[i]!=gr[j]:continue
            k=x*(y-int(i==j))
            A+=k*(int(i==j)-p[i]-p[j]+p2)
            B+=k
            M+=k*int(i==j)
            C+=k*x
    w0=(1-p2)*F(n+1,6*n)
    slope=A/(8*n)+F((3*n+2)*B-(n+2)*M-2*C,24*n**3)
    if H>=8:assert H/64<=slope<=H*F(15,100)
    assert B<=4*H*n
    return w0,slope
def parts(n,m=None):
    if n==0:
        yield []
        return
    for i in range(1,min(n,m or n)+1):
        for tail in parts(n-i,i):yield [i]+tail
def enum_signs(sizes):
    # All named bit patterns averaged exactly with the residual permutations integrated.
    n=sum(sizes);g=np.repeat(groups(sizes),sizes);d=len(sizes)
    c=np.repeat(np.arange(d),sizes);num=[0,0];den=[0,0]
    sets=list(set(g)-{-1})
    # jitter is independent, with uniform permutations within each sign.
    for bits in product([0,1],repeat=n):
        k=[0]*d
        for i,x in enumerate(bits):k[c[i]]+=x
        z=sum(k)
        sq=sum((n*o-m*z)**2 for o,m in zip(k,sizes))
        # multiply the conditional 2-trace shift by 6*n^3
        nn=3*sq+(z+1)*(z*z-sum(y*y for y in k))+(n-z+1)*((n-z)**2-sum((s-y)**2 for s,y in zip(sizes,k)))
        val=1
        for h in sets:
            a=sum(y for y,t in zip(k,groups(sizes)) if t==h)
            m=sum(y for y,t in zip(sizes,groups(sizes)) if t==h)
            val*=3**a+3**(m-a)
        num[0]+=nn;den[0]+=1
        num[1]+=val*nn;den[1]+=val
    w0,w=map(lambda k:F(num[k],den[k]*6*n**3),[0,1])
    return w0,4*(w-w0)
def mask_checks(sizes,seed):
    n=sum(sizes)
    rng=np.random.default_rng(seed)
    c=I2(np.repeat(np.arange(len(sizes)),sizes))
    a=I2(rng.permutation(n));b=I2(rng.permutation(n))
    A=list(range(n));d=range(len(sizes))
    _,_,prob=geom(sizes)
    y=[sum(int(a[i])-int(b[i]) for i in A if c[i]==j) for j in d]
    expect=F(sum(z*z for z in y),n**3)
    total=0
    def direct(sample,h=None):
        # Alternative enumeration of ordered products with exact inclusion weights.
        edges=[]
        for i,j in combinations(sample,2):
            i,j=int(i),int(j)
            if c[i]==c[j] or (h is not None and h!=c[i] and h!=c[j]):continue
            v=int(a[i]>a[j])-int(b[i]>b[j])
            if not v:continue
            u=[v*(int(c[i]==k)-int(c[j]==k)) for k in d]
            if h is not None:u=[u[h]]
            edges.append(({i,j},u))
        out=0
        for s,t in edges:
            for r,u in edges:
                inner=sum(int(x)*int(z) for x,z in zip(t,u))
                if not inner:continue
                m=s|r
                if h is None:
                    pi=F(math.comb(len(sample),len(m)),math.comb(n,len(m)))
                else:
                    h0=sum(1 for v in sample if c[v]==h)
                    h1=sum(1 for v in m if c[v]==h)
                    pi=prob[h]*F(math.comb(h0,h1),math.comb(sizes[h],h1))*F(
                        math.comb(len(sample)-h0,len(m)-h1),math.comb(n-sizes[h],len(m)-h1))
                out+=F(inner,n**3)/pi
        return out
    for q in range(4,n+1):
        v=0
        for chosen in combinations(A,q):
            exact=direct(chosen)
            approx=dll.spot(n,q,I4(chosen),c,a,b,0,0,1.)
            assert abs(float(exact)-approx)<2.e-11
            v+=exact;total+=1
        assert v/math.comb(n,q)==expect
        v=0
        for h,m in enumerate(sizes):
            r=min(m,max(q//2,q-(n-m)))
            ins=[i for i in A if c[i]==h];outs=[i for i in A if c[i]!=h]
            v1=0
            for first in combinations(ins,r):
                for last in combinations(outs,q-r):
                    chosen=first+last
                    exact=direct(chosen,h)
                    approx=dll.spot(n,q,I4(chosen),c,a,b,r,m,float(prob[h]))
                    assert abs(float(exact)-approx)<2.e-11
                    v1+=exact;total+=1
            v+=prob[h]*v1/(math.comb(m,r)*math.comb(n-m,q-r))
        assert v==expect
    return dict(sizes=sizes,masks=total,target=str(expect))
def adapt():
    # Enumerate every bit response path for a greedy or myopic adaptive observer.
    rows=[]
    for theta in [0.1,0.25,0.5,0.6]:
        for mode in (0,1,2):
            pp=[(1.,[(0,0)]*4)];kl=0
            for j in range(12):
                nxt=[]
                for prob,counts in pp:
                    mus=[math.tanh((r-t)*math.atanh(theta)) for r,t in counts]
                    admissible=[i for i,cnt in enumerate(counts) if sum(cnt)<4]
                    h=max(admissible,key=lambda i:([abs(mus[i]),-abs(mus[i]),-sum(counts[i])][mode],-i))
                    bias=theta*mus[h]
                    for bit in (0,1):
                        x=(1+(1-2*bit)*bias)/2
                        kl+=prob*x*math.log(2*x)
                        copy=counts.copy();r,t=counts[h]
                        copy[h]=(r+1-bit,t+bit);nxt.append((prob*x,copy))
                pp=nxt
                assert abs(sum(x[0] for x in pp)-1)<2.e-12
                bound=theta**4*j*(j+1)/2
                assert kl<=bound+1.e-13
                rows.append(dict(theta=theta,mode=mode,reads=j+1,kl=kl,bound=bound))
    return rows
def check():
    nsign=npart=0
    for n in range(2,11):
        for sizes in parts(n):
            if len(sizes)<2:continue
            assert theory(sizes)==enum_signs(sizes),(sizes,theory(sizes),enum_signs(sizes))
            nsign+=2**n;npart+=1
    masks=[mask_checks(c,i+7215) for i,c in enumerate(([2,2],[2,1,1,1],[3,3],[4,3],[5,1,1],[4,2,2],[2,2,2,2],[7,1,1],[3,2,2,1]))]
    for n in (32,64,128,256,512,1024,4096):
        for a in range(1,n//8+1):
            theory([n-a,a])
    # 8r parity with equal halves and t=14 participating sites/interval/cell.
    for d in [2,4,64]:
        m=64;t=14;n=d*m;y=[];ranks=[];signs=list(product([-1,1],repeat=4))
        alt=[]
        for s in signs:
            a=np.zeros((d,m),float)
            for i,(z,w) in enumerate([(s[0],s[1]),(-s[0],-s[1]),(s[2],s[3]),(-s[2],-s[3])]):
                a[:,i*t:(i+1)*t]=10*i+np.where(np.arange(d)<d//2,2+z,3+w)[:,None]
            a[:,4*t:]=50
            key=a.ravel()+np.arange(n)/(4*n)
            row=key.argsort().argsort().reshape(d,m)
            y.append(row.sum(1));ranks.append(row)
            alt.append(math.prod(s))
        y=np.array(y,dtype=np.int64)
        part=np.array(alt)>0
        def w(x):
            return F(2*int(((8*x-x.sum(0))**2).sum()),8**3*n**3)
        assert w(y[part])==F(t**4,2*m**3) and w(y[~part])==0
        assert (np.sort(np.array(ranks)[part],axis=0)==np.sort(np.array(ranks)[~part],axis=0)).all()
        for j in range(4):
            assert sorted(s[:j]+s[j+1:] for s,cl in zip(signs,part) if cl)==sorted(s[:j]+s[j+1:] for s,cl in zip(signs,part) if not cl)
    adaptive=adapt();write('adapt.csv',adaptive)
    x=dict(checked=npart,signs=nsign,mask_problems=masks,num_masks=sum(s['masks'] for s in masks),
        adaptive_checks=len(adaptive),gap=str(F(14**4,2*64**3)))
    print(x)
    (DIR/'checks.json').write_text(json.dumps(x,indent=2)+'\n')
if __name__=='__main__' and '--check' in sys.argv:check()
