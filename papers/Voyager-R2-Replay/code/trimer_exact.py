"""T41. Balanced colour extremum and independent one- and two-tag check."""
from photo_core import *
from collections import Counter
from functools import partial
OUT=ROOT/'results'/'trimer'
OUT.mkdir(parents=True,exist_ok=True)
def table(name,rows):
    rows=list(rows)
    with (OUT/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,dict.fromkeys(k for r in rows for k in r),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def put(name,X):
    (OUT/(name+'.json')).write_text(json.dumps(X,indent=1,allow_nan=False,
        default=lambda x:x.item())+'\n')
def faces(l):
    a=np.arange(l*l).reshape(l,l)
    r=np.roll(a,-1,axis=0)
    s=np.roll(a,-1,axis=1)
    z=np.roll(r,-1,axis=1)
    return [np.array([v.ravel(),r.ravel(),s.ravel()]).T for v in (a,z)]
def codes(l):
    i,j=np.divmod(np.arange(l*l),l)
    def d(i,j):return (i+j-1-((i-j)%3==0))%3
    return np.array([(i-j)%3,d(i,j),d(-i,-j)])
def types(col,F):
    a,b,c=col[F].T
    mono=(a==b)&(b==c)
    rainbow=(a!=b)&(b!=c)&(a!=c)
    missing=[np.sum(~mono&~rainbow&(a!=i)&(b!=i)&(c!=i)) for i in range(3)]
    assert np.sum(mono)+np.sum(rainbow)+sum(missing)==len(a)
    return int(sum(rainbow)),np.array(missing),mono
def census():
    l=3;n=3;v=set(range(l*l))
    fs=faces(l)
    hits=Counter()
    maximizers=[]
    for a in combinations(range(9),3):
        for b in combinations(sorted(v-set(a)),3):
            c=np.full(9,2);c[list(a)]=0;c[list(b)]=1
            y=[types(c,f) for f in fs]
            r,b1,f1=y[0];s,b2,f2=y[1]
            assert np.all(r+2*b1==s+2*b2)
            delta=s-r
            assert abs(delta)<=2*n
            hits[delta]+=1
            if abs(delta)==2*n:
                j=int(delta>0)
                assert y[1-j][0]==0 and not np.any(y[j][1])
                assert y[j][2].sum()==n
                assert np.all(np.bincount(fs[j][y[j][2]].ravel(),minlength=l*l)==1)
                maximizers.append(tuple(c))
    orbit=set()
    from itertools import permutations
    for c in codes(l)[1:]:
        for shift in product(range(l),repeat=2):
            r=np.roll(c.reshape(l,l),shift,axis=(0,1)).ravel()
            for a in permutations(range(3)):orbit.add(tuple(np.array(a)[r]))
    assert sum(hits.values())==1680 and set(maximizers)>=orbit and hits[2*n]>0
    return dict(total=sum(hits.values()),hist=dict(sorted(hits.items())),extreme=len(maximizers),
                translated_permuted_trimers=len(orbit),unaccounted=len(set(maximizers)-orbit))
def generator(l,u,theta):
    events=[e for a,F in zip([1+u,1-u],faces(l)) for f in F
               for e in face(tuple(map(int,f)),theta,a/6)]
    return full(l*l,events)
def calc():
    l=6;n=12;N=l*l
    colors=codes(l)
    results=[];terms=[];worst=0.;err={}
    def check(name,x):
        nonlocal worst
        d=float(np.max(np.abs(x)))
        err[name]=max(err.get(name,0.),d)
        worst=max(worst,d)
        assert d<1.e-9,(name,d)
    L0=generator(l,0,1)[0]
    I=np.eye(3)
    rows={}
    for t,u in product([0,.5,1],[-1,-.5,0,.5,1]):
        L,G=generator(l,u,t)
        check('one',L-L0)
        # Every binary subset jump from a face agrees separately with pair clocks.
        for y in [1+u,1-u]:
            for v in product([0,1],repeat=3):
                def counts(theta):
                    law=Counter()
                    for p,q in face((0,1,2),theta,y/6):
                        a=np.array(v);a[perm(3,p)]=v
                        if tuple(a)!=v:law[tuple(a)]+=q
                    return law
                g,h=counts(t),counts(1)
                check('binary',np.array([0.]+[g[k]-h[k] for k in set(g)|set(h)]))
        for j,c in enumerate(colors):
            assert np.all(np.bincount(c)==n)
            X=I[c];Y=np.kron(X,X)
            check('eigen',L@X+(3 if not j else 2)*(X-1/3))
            A=G@Y;C=G@A/2
            a,b=[np.einsum('kij,ij->k',factors(),Y.T@r)/n for r in (A,C)]
            j1,j2=a[1],b[1]
            a1,a2=3*a[2:].sum(),3*b[2:].sum()
            sig=1-u if j==1 else 1+u
            check('linearJ',j1-(1-t)*(3 if j==0 else sig))
            check('linearA',a1-(6*t if j==0 else 4*t+2*(1-t)*(2-sig)))
            terms.append(dict(code='cde'[j],theta=t,u=u,j1=j1,j2=j2,a1=a1,a2=a2))
            for x in (1.e-4,.01,.1,1.):
                Z,z=pair([(L*x,G*x)],c)
                target=n*((I-1/3)*np.exp(-(3 if j==0 else 2)*x)+1/3)
                check('expected',Z-target)
                check('zero',np.array([z[k] for k in ('J','R0','R1','R2')]))
                rows[t,u,j,x]=np.array([z[k] for k in ('D','J2','A','varD')])
                results.append(dict(code='cde'[j],theta=t,u=u,x=x,**z))
    for (t,u,j,x),v in rows.items():
        check('mirror',v-rows[t,-u,3-j if j else 0,x])
        if j==0:check('same',v-rows[t,0,j,x])
        if t==1:check('swap',v-rows[t,0,j,x])
    census3=census()
    audit=dict(enumeration=census3,worst=worst,checks=err)
    print(audit)
    table('coeff',terms);table('moments',results);put('check',audit)
if __name__=='__main__':calc()
