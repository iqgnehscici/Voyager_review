"""T43 common construction and checks. No particle coordinates or identities used for scoring."""
from trimer_exact import *
from fractions import Fraction as F
from scipy.stats import norm
OUT=ROOT/'results'/'palette'
OUT.mkdir(parents=True,exist_ok=True)
def table(name,rows):
    rows=list(rows)
    with (OUT/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,dict.fromkeys(k for r in rows for k in r),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def put(name,X):
    (OUT/(name+'.json')).write_text(json.dumps(X,indent=1,allow_nan=False,
        default=lambda x:x.item())+'\n')
def grids():
    for q,kappa in product((2,4,6,8),(3,12)):
        m=q**4;l=m*kappa;n=l*l//3
        yield dict(q=q,kappa=kappa,l=l,n=n,m=m,x=m/n,h=1/q**2,a=l//q)
def cases():
    s=0
    for d in grids():
        for law in 'UDBSH':
            yield dict(id=s,**d,law=law,N=4096)
            s+=1
def paint(i,j,a):
    i=np.asarray(i);j=np.asarray(j)
    c=(i-j)%3;z=(i+j-1-(c==0))%3
    inside=(i<a)&(j<a)
    f=np.where(inside,c,z)
    g=np.where(inside,np.array([0,3,1])[z],np.where((c==0)&((i+j)%2==1),3,c))
    return z,f,g
def triangles(d):
    """Each 12x12 cell offers a close group of three disjoint downward triangles.
    Alternate horizontal shifts by 3 to balance the two split bulk choices."""
    a,l,m=d['a'],d['l'],d['m']
    assert not l%12 and not a%12
    coords=[]
    for inside,need in [(True,d["q"]**2),(False,m-d['q']**2)]:
        todo=need
        for i in range(0,l,12):
            if not todo:break
            for j in range(0,l,12):
                if not todo:break
                if ((i<a and j<a)!=inside):continue
                # anchors of color 0,1,2, separated by period gaps.
                shift=3*((need-todo)%2)
                coords.extend([(i+p,j+1+shift) for p in (1,5,9)])
                todo-=1
        assert not todo
    return np.asarray(coords,dtype=np.int64)
def check_grid(d):
    a,l,m,q=d["a"],d["l"],d["m"],d["q"]
    z=triangles(d);i,j=z.T
    rr=(i<a)&(j<a)
    assert rr.sum()==3*q*q
    for b in (rr,~rr):
        assert (np.bincount((i[b]-j[b])%3)==sum(b)//3).all()
    f=z[:,None,:]+np.array([[1,1],[1,0],[0,1]])
    assert len(np.unique(f.reshape(-1,2),axis=0))==9*m and f.max()<l
    assert np.all(np.all(f<a,axis=-1)==rr[:,None])
    masks=paint(*np.moveaxis(f,-1,0),a)
    ct=[]
    for mask in masks:
        rgb=np.all(np.diff(np.sort(mask,axis=1),axis=1)>0,axis=1)
        mono=(mask[:,0]==mask[:,1])&(mask[:,1]==mask[:,2])
        assert np.all(rgb|mono)
        ct.append(int(rgb.sum()))
    assert ct==[2*m,2*m+q*q,3*m-q*q]
    active0=np.any(masks[2][~rr]==0,axis=1)
    assert 2*active0.sum()==len(active0)
    ns=[]
    for s in range(3):
        pop=np.zeros(4,np.int64)
        for area,i0 in ((a*a,0),(l*l-a*a,a)):
            u,v=np.mgrid[i0:i0+6,0:6]
            c=paint(u,v,a)[s]
            pop+=np.bincount(c.ravel(),minlength=4)*(area//36)
        ns.append(pop.tolist())
    assert ns[0]==ns[1]==[d['n']]*3+[0]
    p=d['n']//(q*q)
    assert ns[2]==[(d['n']+p)//2,d['n'],d['n']-p,(d['n']+p)//2]
    return dict(**d,hot_d=ct[0],hot_F=ct[1],hot_G=ct[2],hot_Gsplit=int(active0.sum()),n0=ns[2][0],n1=ns[2][1],n2=ns[2][2],n3=ns[2][3])
def turn(a,b,c):
    z=np.zeros((4,4),np.int64)
    for v,w in [(a,b),(b,c),(c,a)]:
        z[w,v]+=1;z[v,v]-=1
    return z
TURNS=np.array([turn(0,1,2),turn(0,2,1),turn(3,1,2),turn(3,2,1)])
IDX=np.array([0,3,1])
MERGE=np.eye(3,dtype=np.int64)[[0,1,2,0]]
def subtract(x):
    a=x[:,[0,2,3,2],[2,0,2,3]]
    reduced=x-np.einsum('ni,ijk->njk',a,TURNS)
    return reduced[:,IDX][:,:,IDX]
def exact():
    assert not subtract(TURNS).any()
    for a,b,c in [(0,3,1),(3,1,0),(0,1,3)]:
        t=turn(a,b,c);assert (subtract(t[None])[0]==t[IDX][:,IDX]).all()
        diag=np.diag(MERGE.T@t@MERGE)
        assert (3*diag-diag.sum()==[-1,-1,2]).all()
    l=6;N=l*l;n=N//3
    rng=np.random.default_rng(621430)
    edges=np.array([(x,y) for delta in faces(l)[0] for x,y in combinations(delta,2)])
    assert len(set(tuple(sorted(e)) for e in edges))==3*N
    rows=[]
    for r in [.01,.1,.5,2,0]:
        for j in range(6 if r else 1):
            w=rng.random(len(edges))
            w*=r/np.bincount(edges.ravel(),np.repeat(w,2)).max()
            c=rng.permutation(np.arange(N)%3)
            L,G=full(N,[(tuple(e),a) for a,e in zip(w,edges)])
            X,y=pair([(L,G)],c)
            s=9/4*math.exp(2*r)*r*y['D']
            assert abs(y['J'])<1.e-9 and y['J2']<=s+1.e-9 and abs(y['areaerr'])<1.e-9
            rows.append(dict(r=r,j=j,J2=y['J2'],bound=s,ED=y['D'],areaerr=y['areaerr']))
    table('local',rows)
    g=paint(*np.divmod(np.arange(N),l),3)[2]
    Y=np.eye(4)[g]
    LL=[generator(l,u,0)[0] for u in [-1,0,1]]
    worst=0.
    for x in (.1,1.,2.):
        mean=[Y.T@expm(x*A)@Y for A in LL]
        worst=max(worst,np.max(np.abs(np.array(mean)-mean[0])))
    assert worst<1.e-9
    grid=[check_grid(d) for d in grids()]
    table('structure',grid)
    return dict(mean_error=worst,Nlocal=len(rows),margin_slack=min(a['bound']-a['J2'] for a in rows if a['r']>0),
                max_identity=max(abs(a['areaerr']) for a in rows),outer_types=4)
SCALE=10**42
def lo(a,b):return a//b
def hi(a,b):return -((-a)//b)
def weight(mode,ratio,L,rounding):
    # Relative weights normalized to one at the mode. Rounded away from the exact sequence.
    v=[0]*(L+1);v[mode]=SCALE
    for j in range(mode,0,-1):
        a,b=ratio(j);v[j-1]=rounding(v[j]*b,a)
    for j in range(mode+1,L+1):
        a,b=ratio(j);v[j]=rounding(v[j-1]*a,b)
    return v
def bound(q):
    m=q**4;L=2*m
    p=lambda j:(5*m,3*j);b=lambda j:((L+1-j)*5,j)
    def band(ta,mode,poi):
        l=weight(mode,ta,L,lo);r=weight(mode,ta,L,hi)
        s,t=sum(l),sum(r)
        if poi:
            a,d=ta(L+1)
            t+=hi(r[L]*a,d-a)
        assert t>=s>0
        return [lo(u*SCALE,t) for u in l],[hi(v*SCALE,s) for v in r]
    l1,r1=band(p,5*m//3,True)
    l2,r2=band(b,5*(L+1)//6,False)
    a=F(sum(map(min,l1,l2)),SCALE)
    b=F(sum(map(min,r1,r2)),SCALE)
    assert 0<a<b<1
    top=sum(F(18**i,math.factorial(i)) for i in range(128))
    err=(a-4*m/top-F(13,144))/2
    assert q!=8 or err>F(1,5)
    cut=math.sqrt(5*math.log(5)/4)
    return dict(m=m,common_lo=str(a),common_hi=str(b),common=float(a),
                touch=13/144,hot_margin_upper=float(4*m/top),PE_bound=str(err),
                certified=lo(err.numerator*10**10,err.denominator)/10**10,
                gaussian_PE=.5+norm.cdf(cut/math.sqrt(5))-norm.cdf(cut))
def gridwrite():
    put('checks',exact())
    a=[bound(q) for q in [2,4,6,8]]
    put('common',a)
    print('Bayes PE',[(r['m'],r['certified'],r['gaussian_PE']) for r in a])
    g=np.random.default_rng(621431);allcases=list(cases())
    lines=[str(len(allcases))];seen=set()
    table('cases',allcases)
    for r in allcases:
        seeds=g.bit_generator.random_raw(32);seen.update(seeds.tolist())
        lines+=[' '.join(str(r[key]) for key in ('id','q','kappa','law','N')),' '.join(map(str,seeds))]
    assert len(seen)==32*len(allcases)
    (OUT/'paths.in').write_text('\n'.join(lines)+'\n')
    print('all 40 cases ready')
if __name__=='__main__':gridwrite()
