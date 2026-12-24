"""T45 controls and exact spatial checks. No Monte Carlo results."""
from rare_design import ROOT,paint
from fractions import Fraction as F
from itertools import combinations
import numpy as np, math,csv,json
OUT=ROOT/'results'/'stress';OUT.mkdir(exist_ok=True,parents=True)
def save(k,rows):
    with (OUT/(k+'.csv')).open('w') as f:
        w=csv.DictWriter(f,dict.fromkeys(k for r in rows for k in r),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def masks(l):
    i,j=np.divmod(np.arange(l*l),l)
    a=l//2;inside=(i<a)&(j<a)
    c=(i-j)%3;d=(i+j-1-(c==0))%3
    return np.stack([np.where(inside,c,d),paint('R',dict(a=a,q=2),i,j),
        np.where(inside,paint('R',dict(a=a//2,q=2),i,j),2)],axis=0)
def bank(l,f,col):
    dim=[];tri=[]
    a=l//2;cov=np.zeros((3,4,4),int)
    # transfer in units y/6 where y=1-exp(-18)
    for inside in [True,False]:
        p=l//36 if inside else l//12
        u=[i for i in range(3,l-3,3) if i not in (a-3,a)]
        slots=iter([(i,j) for i in u for j in u if ((i<a and j<a)==inside)])
        howmany=int(f*p+F(1,2))
        for unit in range(p):
            dim0=[];tri0=[]
            for di,dj in [(0,0),(1,0),(0,1)]:
                for t in range(6):
                    i,j=next(slots)
                    z=(i+di)*l+j+dj
                    b=(z+l+1,z+l,z+1)
                    if t<3:tri0.append(b)
                    dim0.append(tuple(combinations(b,2))[t//2])
            def mat(sites,w):
                m=np.zeros((3,4,4),int)
                for h in sites:
                    for i,j in combinations(h,2):
                        # All nearest neighbors in periodic basis, no wrap needed here.
                        assert abs(i-j) in (l-1,l,1)
                        for u,c in enumerate(col):
                            b,v=c[i],c[j]
                            if b!=v:m[u,b,v]+=w;m[u,v,b]+=w
                return m
            a0,a1=mat(dim0,3),mat(tri0,2)
            assert np.array_equal(a0[:2],a1[:2])
            if unit<howmany:tri+=tri0;cov+=a1
            else:dim+=dim0;cov+=a0
    x=[i for h in (dim+tri) for i in h]
    assert len(x)==len(set(x)) and min(x)>=0 and max(x)<l*l
    assert (len(dim)+2*len(tri))==2*l
    return dim,tri,cov
def count(law,l,f,idx):
    return dict(id=idx,l=l,sites=l*l,n=l*l//3,m=l//3,x=1/l,law=law,f=f,N=4096)
def design():
    z=np.random.default_rng(621451);seq=[];geom=[];inputs=[];seeds=set()
    y=1-math.exp(-18);p=1-math.exp(-6)
    for l in (72,144,288,576):
        col=masks(l)
        assert np.bincount(col[0]).tolist()==[l*l//3]*3
        assert (col[1]==3).sum()==l*l//12 and (col[2]==3).sum()==l*l//48
        ref=None
        for law,f in [(t,None) for t in 'UDBS']+[('H',t) for t in (F(0),F(1,16),F(1,8),F(1,4),F(1,2),F(1))]:
            row=count(law,l,-1 if f is None else float(f),len(seq))
            if f is None:ds=ts=[];v=None
            else:
                ds,ts,v=bank(l,f,col)
                if ref is None:ref=v[:2]
                assert np.array_equal(v[:2],ref)
            row['ntiles']=len(ts);row['ndimers']=len(ds)
            row['V_m']=3*len(ts)*(3*p*p-2*p**3)/row['m'] if f is not None else None
            row['peak']=(12 if ts else 9) if f is not None else 2/l
            seq.append(row)
            for k,c in enumerate('FRW'):
                geo=dict(**row,code=c,ED=v[k].sum()*y/6 if v is not None else None)
                geo.update({f'n{j}':int((col[k]==j).sum()) for j in range(4)})
                if v is not None:geo['means_off']=json.dumps((v[k]*y/6).tolist())
                geom.append(geo)
            inputs.append(f"{row['id']} {l} {law} 4096 {len(ds)} {len(ts)}")
            inputs+=[' '.join(map(str,line)) for line in ds+ts]
            r=z.bit_generator.random_raw(32);seeds.update(r.tolist())
            inputs.append(' '.join(map(str,r)))
    assert len(seeds)==32*len(seq)==1280
    return seq,geom,'\n'.join([str(len(seq))]+inputs)+'\n'
def setup():
    seq,geo,raw=design()
    save('cases',seq);save('geometry',geo)
    (OUT/'paths.in').write_text(raw)
    print('T45 mean, site and disjointness checks passed')
if __name__=='__main__':setup()

