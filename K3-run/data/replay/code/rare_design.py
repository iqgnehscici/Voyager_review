"""T44. Exact checks for incident patterns by equivalent-axis counts, no outcome data."""
from palette_design import cases,grids,turn,ROOT,triangles
from collections import Counter
from itertools import product
import numpy as np,json,csv
OUT=ROOT/'results'/'rare'
OUT.mkdir(exist_ok=True,parents=True)
def save(key,rows):
    with (OUT/(key+'.csv')).open('w') as f:
        a=csv.DictWriter(f,dict.fromkeys(k for r in rows for k in r),lineterminator='\n')
        a.writeheader();a.writerows(rows)
def paint(code,d,i,j):
    c=(i-j)%3;a=d['a'];p=3*d['q']
    if code=='G':
        inside=(i<a)&(j<a);base=np.where((c==0)&((i+j)%2==1),3,c)
    else:
        base=c
        if code=='P':
            inside=(i%p>=1)&(i%p<5)&(j%p>=1)&(j%p<5)
        elif code in 'CR':
            b=2 if code=='C' else 1
            inside=(i>=b)&(i<a+2)&(j>=b)&(j<a+2)
        else:raise ValueError
    return np.where(inside,np.array([0,3,1])[(i+j-1-(c==0))%3],base)
def axes(code,d):
    l=d['l'];a=d['a']
    def key(i):
        if code=='G':return (i%6,i<a)
        if code=='P':return i%(3*d['q'])
        return (i%3,(1 if code=='R' else 2)<=i<a+2)
    orbit={}
    for i in range(l):
        t=(key(i),key((i+1)%l))
        if t not in orbit:orbit[t]=[i,0]
        orbit[t][1]+=1
    return list(orbit.values())
def geometry(code,d,brute=False):
    l=d['l'];s=d['n']//d['q']**2
    ax=[(i,1) for i in range(l)] if brute else axes(code,d)
    ii,jj=np.array([(i,j) for i,_ in ax for j,_ in ax]).T
    wt=np.array([wi*wj for _,wi in ax for _,wj in ax],np.int64)
    z=[paint(code,d,(ii+di)%l,(jj+dj)%l) for di,dj in [(0,0),(1,0),(0,1),(1,1)]]
    tot=np.bincount(z[0],weights=wt,minlength=4).astype(np.int64)
    assert sum(tot)==l*l and (code=='G' or tot[3]==s)
    colors=np.array([0,1,2,0])
    b=np.zeros(3,dtype=np.int64)
    # Count each undirected edge once in the upward layer. Recheck on the downward layer.
    records={}
    for sign,f in enumerate((0,3)):
        c=[z[f],z[1],z[2]];w=np.zeros_like(b)
        for j in range(3):
            x=colors[c[j]];y=colors[c[(j+1)%3]]
            for k in (x,y):
                for h in range(3):w[h]+=wt[(x!=y)&(k==h)].sum()
        if sign:assert (b==w).all()
        else:b=w
        types=Counter()
        for ijk,a in zip(zip(*c),wt):
            if 3 in ijk:types[''.join(map(str,sorted(ijk)))]+=int(a)
        records[['up','down'][sign]]=dict(types)
        if code in 'RP':
            assert dict(types)==({'003':s,'133':s} if sign==0 else {'013':2*s,'333':s//3}),types
            m={k:0 for k in ['+','-','0']}
            for key,val in types.items():
                u,v,w=map(int,key)
                for y in (turn(u,v,w),turn(v,u,w)):
                    X=y[0,3]-y[3,0];Y=y[0,3]+y[3,0]-y[1,3]-y[3,1]
                    assert (Y==0 and X in (-1,0,1)) if sign else (X==0 and abs(Y)==2)
                    m['0' if X+Y==0 else ('+' if X+Y>0 else '-')]+=val
            assert m['+']==m['-']==2*s
    if code in 'RP':
        assert records['up']['003']==records['up']['133']==s
    return dict(**d,code=code,s=s,H0=s*d['x'],**{f'pop{i}':int(y) for i,y in enumerate(tot)},
        **{f'b{i}':int(y) for i,y in enumerate(b)},**{k:json.dumps(t,sort_keys=True) for k,t in records.items()})
def check():
    rows=[]
    for d in grids():
        for c in 'GRPC':
            a=geometry(c,d)
            if d['q']==2:assert a==geometry(c,d,True)
            rows.append(a)
        z=triangles(d);i,j=z.T
        from palette_design import paint as old
        for r,s in [(1,0),(0,1),(1,1)]:
            assert np.array_equal(paint('G',d,i+r,j+s),old(i+r,j+s,d['a'])[2])
    return rows
def setup():
    save("geometry",check())
    rng=np.random.default_rng(621441)
    rows=list(cases());save('cases',rows)
    lines=[str(len(rows))];unique=set()
    for d in rows:
        seeds=rng.bit_generator.random_raw(32);unique.update(seeds.tolist())
        lines+=[' '.join(str(d[k]) for k in ('id','q','kappa','law','N')),' '.join(map(str,seeds))]
    assert len(unique)==len(rows)*32
    (OUT/'paths.in').write_text('\n'.join(lines)+'\n')
    print("All masks and triangle counts verified. T44 seeds ready.")
if __name__=='__main__':setup()

