"""Four-terminal release. All 24 atoms, 16 indicators, and both laws by rational sums."""
import json,itertools,math
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
sites=(0,1,2,3)
S4=list(itertools.permutations(sites))
def composite(l,r):return tuple(l[i] for i in r)
def sign(p):return (-1)**sum(i>j for i,j in itertools.combinations(p,2))
def trans(a,b):
    g=list(sites);g[a],g[b]=b,a
    return tuple(g)
def gate(a,b,u):return {sites:1-u,trans(a,b):u}
def apply(h,m):
    out=defaultdict(F)
    for p,q in itertools.product(h,m):out[composite(q,p)]+=h[p]*m[q]
    assert sum(out.values())==1
    return out
def make(v=F(0),s=F(0),read=3):
    # v=e^-2b on the two long flanks. s=exp(-central b2/3)
    # tracer mode s^3, central parity in the swap law s^6.
    a={sites:F(1)}
    for i,p in [(2,(1-v)/2),(3,F(1,3)),(0,F(1,4))]:a=apply(a,gate(1,i,p))
    for pure in (False,True):
        c={}
        q=s**3
        for x in S4:
            if x[1]!=1:continue
            f=sum(x[i]==i for i in (0,2,3))
            if pure:c[x]=(1+(f-1)*q)/3 if sign(x)==1 else F()
            else:c[x]=(1+2*(f-1)*q+sign(x)*q**2)/6
        yield apply(apply(a,c),gate(1,read,(1-v)/2))
def measurements(h,B):
    count=[B.count(a) for a in B]
    def R(p):return sum(F(B[j]==B[i],count[i]) for i,j in enumerate(p))
    a=sum(R(p)*v for p,v in h.items()); V=sum((R(p)-a)**2*v for p,v in h.items())
    return a,V
def image(h,m):
    p=defaultdict(F)
    for f,t in h.items():p[tuple(sorted(f[i] for i in m))]+=t
    return p
def score(v=F(0),s=F(0),read=3):
    d,e=make(v,s,read)
    maxdev=F()
    for k in range(5):
        for m in itertools.combinations(sites,k):
            p=image(d,m)
            assert image(e,m)==p
            err=sum(abs(p[r]-F(1,math.comb(4,k))) for r in itertools.combinations(sites,k))/2
            maxdev=max(err,maxdev)
    f=sum(abs(e[p]-d[p]) for p in S4)/2
    data=[]
    for b in (sites,(0,1,2,2)):
        a,bv=measurements(d,b);c,cv=measurements(e,b)
        assert a==c
        data.append(dict(R=str(a),V0=str(bv),V1=str(cv),X=str(cv-bv),number=float(cv-bv)))
    if v==0 and s==0 and read==3:
        assert maxdev==0 and all(d[p]==F(1,24) for p in S4)
        assert data[0]['X']=='1/6' and data[1]['X']=='-1/12'
        assert all(e[composite(trans(1,3),p)]==e[p]==e[composite(p,trans(1,2))] for p in S4)
        for p in S4:
            dot=int(p[1]==1)-int(p[2]==1)-int(p[1]==3)+int(p[2]==3)
            assert e[p]==F(2+sign(p)*dot,48)
    return dict(first_last_v=str(v),center_s=str(s),reader=read,TV_binary=str(maxdev),
                TV_perm=str(f),bins=data,masses=[str(e[p]) for p in S4])
if __name__=='__main__':
    rows=[score(),score(read=2)]+[score(F(1,z**3),F(1,z)) for z in (2,4,8,16,32,64,128)]
    for d in rows:print(d['first_last_v'],d['reader'],d['TV_binary'],d['TV_perm'],[a['X'] for a in d['bins']])
    Path('checks/mixed_four.json').write_text(json.dumps(dict(permutations=S4,rows=rows),indent=1)+'\n')
