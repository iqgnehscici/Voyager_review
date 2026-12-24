"""T19A. Exact Q(sqrt(3)) tile convolution and independent 9!-state bath propagation."""
from tricolor import *
from collections import defaultdict
from scipy.linalg import expm
def mul(x,y):
    a,b=x;c,d=y;return a*c+3*b*d,a*d+b*c
def add(x,y):return x[0]+y[0],x[1]+y[1]
def algebra(g):
    atoms=[(4+2*g,4),(4+2*g,-2),(4+2*g,-2)]+[(2-2*g,0)]*3
    dist=defaultdict(lambda:(0,0))
    for j in it.product(range(6),repeat=3):
        k=sum((D[j[s]] if s==0 else np.roll(D[j[s]],s,axis=0)) for s in range(3))
        mass=mul(mul(atoms[j[0]],atoms[j[1]]),atoms[j[2]])
        key=tuple(int(x) for x in k.flat)
        dist[key]=add(dist[key],mass)
    return dist
def check():
    ref,alt=map(algebra,[0,1])
    P=18**3
    assert tuple(map(sum,zip(*ref.values())))==(P,0)
    assert tuple(map(sum,zip(*alt.values())))==(P,0)
    row=[defaultdict(lambda:(0,0)) for _ in range(2)]
    circ=(0,0);rows=[]
    for k,(a,b) in ref.items():
        c,d=alt[k];x=np.array(k).reshape(3,3)
        even=np.array_equal(x,np.roll(x,(1,1),axis=(0,1)))
        if even:
            circ=add(circ,(a,b))
            m,l=c-a,d-b
            assert (m>=0 and (l>=0 or m*m>=3*l*l)) or (l>0 and 3*l*l>=m*m)
        else:assert (c,d)==(0,0)
        for r,y in zip(row,[(a,b),(c,d)]):r[k[::3]]=add(r[k[::3]],y)
        rows.append(dict(key=''.join(map(str,k)),ref0=a,ref3=b,alt0=c,alt3=d,denom=P,circ=int(even)))
    assert row[0]==row[1]
    assert circ==(P*(6**3+6)//729,0)
    write('nine_exact.csv',rows)
    return [{sum(k[i]*4**p for p,i in enumerate((0,1,3,4))):(a+b*sqrt(3))/P for k,(a,b) in d.items()} for d in (ref,alt)]
def run():
    table=check()
    X=np.array(list(it.permutations(range(9))),dtype=np.int16)
    m=len(X);pows=9**np.arange(8,-1,-1,dtype=np.int64)
    z=X@pows
    I=np.arange(9).reshape(3,3)
    blocks=[*I,*[3*H+(H+t)%3 for t in H],*I.T]
    maps=[]
    for f in blocks:
        rows=X[:,f].astype(np.int64)
        # inverse image of an action reassigning the destinations
        # permute by multiplying on the right, process gates in reverse.
        a=np.stack([np.searchsorted(z,z+((rows[:,p]-rows)@pows[f])) for p in A]).astype('int32')
        maps.append(a)
    idx=np.zeros(m,dtype=int)
    for i,j in it.product(range(2),repeat=2):
        idx+=(X[:,I[j]]%3==i).sum(1)*4**(2*i+j)
    sizes=np.bincount(idx,minlength=256)
    assert m==362880 and np.count_nonzero(sizes)==len(table[0])
    Z=np.zeros((2,256))
    for i,y in enumerate(table):
        for k,q in y.items():Z[i,k]=q
    expected=Z[:,idx]/sizes[idx]
    res=[]
    for t in (0.,.25,1.,3.,10.):
        out=[]
        for g in (0,1):
            h=np.zeros(m);h[0]=1.
            for r in range(8,-1,-1):
                a=law(Q0,g) if 3<=r<6 else law(np.exp(-3*t),0)
                h=a@h[maps[r]]
            out.append(h)
        U,V=out
        a,b=[np.bincount(idx,weights=z,minlength=256) for z in out]
        err=np.max(abs(np.stack([a,b])-Z))
        d=.5*abs(U-V).sum()
        dc=.5*abs(a-b).sum()
        res.append(dict(bath=t,N=m,cosets=np.count_nonzero(sizes),
            TVref=.5*abs(U-1/m).sum(),TValt=.5*abs(V-1/m).sum(),TVarms=d,TVK=dc,
            TVideal=.5*abs(expected[0]-expected[1]).sum(),
            Ref_ideal=.5*abs(U-expected[0]).sum(),Alt_ideal=.5*abs(V-expected[1]).sum(),
            table_error=err,mass_error=max(abs(1-U.sum()),abs(1-V.sum()))))
        print(res[-1],flush=True)
    write('baths.csv',res)
    assert all(e['table_error']<2e-9 and e['mass_error']<2e-9 for e in res)
    assert res[-1]['Alt_ideal']<1e-8
if __name__=='__main__':run()
