"""T35 on 18 carriers. Conditional laws by integer summation then certified risk intervals."""
from itertools import chain
from collections import defaultdict
from fractions import Fraction as F
import csv,json
from pathlib import Path
from math import factorial
from product_bound import M,grid,test
from boundary import OUT,by_precision,certificate,write
import restore_exact as exact
L_LIST=(1,16,64,256,1024)
def full(n,g,r):
    p,z=exact.pulse(n,g)
    a=n//2+r;b=n-a
    v=exact.flow(p,n,((n,0,0),(0,a,b),(0,b,a)))
    return {tuple(chain.from_iterable(exact.rows(key,n))):w for key,w in v.items() if any(w)},z*factorial(n)**3
def thin(mass,k):
    d={}
    for key,(x,y) in mass.items():
        assert sum(key)==k
        for i,c in enumerate(key):
            if c:
                word=key[:i]+(c-1,)+key[i+1:]
                u,v=d.get(word,(0,0))
                d[word]=u+c*x,v+c*y
    return d
def q60(p,q,z):
    # Lower vectors at Q60. Costs from lost mass are carried to all products.
    pairs=[]
    for v in sorted(p.keys()|q.keys()):
        a,b=p.get(v,(0,0));c,d=q.get(v,(0,0))
        u,_=by_precision(a,b,z,1<<200);w,_=by_precision(c,d,z,1<<200)
        pairs.append((u>>140,w>>140))
    assert 0<=M-sum(a for a,b in pairs)<=len(pairs)
    assert 0<=M-sum(b for a,b in pairs)<=len(pairs)
    return pairs
def intervals(p,q,z,R,levels):
    w=q60(p,q,z)
    return {L:(lo,hi) for L,lo,hi in grid(R).bounds(w,levels)}
def tv_error(p,q,z):
    # Exact radical comparison for single-observation optimal assignment.
    val=[0,0]
    for t in p.keys() & q.keys():
        a,b=p[t];c,d=q[t]
        x,y=(c,d) if exact.pos((a-c,b-d)) else (a,b)
        val[0]+=x;val[1]+=y
    s=1<<150
    x,y=by_precision(*val,2*z,s)
    return F(x,s),F(y,s)
def record(p,q,z,g,r,k,base):
    for m in (p,q):assert tuple(map(sum,zip(*m.values())))==(z,0)
    if k==1 or (r==0 and k<=3):
        assert p==q
    if r and k<=3:
        def flipped(w):return w[:3]+w[6:]+w[3:6]
        for w in p.keys()|q.keys():
            def both(t):
                return exact.add(t.get(w,(0,0)),t.get(flipped(w),(0,0)))
            assert both(p)==both(q)
    pairs=q60(p,q,z)
    h=certificate(p,q,z)
    R=32
    data={L:[lo,hi,R] for L,lo,hi in grid(R).bounds(pairs,L_LIST)}
    x,y=tv_error(p,q,z)
    assert data[1][0]<=x<=y<=data[1][1]
    data[1]=[x,y,0]
    if p==q:
        for L in L_LIST:data[L]=[F(1,2),F(1,2),0]
    for R in (128,512):
        update=[L for L,(a,b,r0) in data.items() if L>1 and (b-a>F(1,2000)
              or a<=F(1,10)<=b or (k==18 and r==0)
              or (r and max(a,base[g,L][0])<=min(b,base[g,L][1])))]
        if update:
            for L,lo,hi in grid(R).bounds(pairs,update):
                a,b,_=data[L]
                assert max(a,lo)<=min(b,hi)
                data[L]=[max(a,lo),min(b,hi),R]
    for L,(lo,hi,R) in data.items():
        if k==18 and r==0:base[g,L]=(lo,hi)
        yield dict(n=6,g=g,r=r,k=k,L=L,words=len(pairs),H2=float(F(h[0],h[2]*8)),
            R=R,lo=float(lo),hi=float(hi),width=float(hi-lo),loQ=str(lo),hiQ=str(hi))
def batch():
    results=[];base={}
    for r in [0,1]:
        n=6
        u,z=full(n,0,r)
        for g in (1.,.5):
            q,d=full(n,g,r)
            assert d==z
            p=u
            print('r g',r,g,flush=True)
            for k in range(18,0,-1):
                results.extend(record(p,q,d,g,r,k,base))
                if k>1:
                    p=thin(p,k);q=thin(q,k);d*=k
                print('k',k,'pairs',results[-1]['words'],'grid',max(t['R'] for t in results[-5:]),flush=True)
    return results
def analyze(res):
    sim={(float(q['g']),int(q['r']),int(q['L'])):(float(q['lo']),float(q['hi'])) for q in
         csv.DictReader((OUT/'launches.csv').open()) if int(q['n'])==6}
    summary=[];mismatch=[]
    for g in (1.,.5):
        for L in L_LIST:
            curves={}
            for r in (0,1):
                cur=[a for a in res if (a['g'],a['r'],a['L'])==(g,r,L)]
                assert len(cur)==18
                cur.sort(key=lambda a:a['k'])
                lo=[F(a['loQ']) for a in cur];hi=[F(a['hiQ']) for a in cur]
                # The experiment with k+1 observations contains the one with k.
                low=[max(lo[i:]) for i in range(18)]
                high=[min(hi[:i+1]) for i in range(18)]
                assert all(a<=b for a,b in zip(low,high))
                curves[r]=low,high
                if L!=1:
                    a,b=sim[g,r,L]
                    if b<float(low[-1]) or a>float(high[-1]):mismatch.append([g,r,L])
            base,btop=[x[-1] for x in curves[0]]
            for r in (0,1):
                low,high=curves[r]
                item=dict(g=g,L=L,r=r,lo=float(base),hi=float(btop),halflo=float(low[8]),halfhi=float(high[8]))
                for name,t,u in [('target',F(1,10),F(1,10)),('vs_census',base,btop)]:
                    # Never infer equality from intersecting intervals.
                    ok=[i+1 for i,x in enumerate(high) if x<t] if (r or name=='target') else []
                    unknown=[i+1 for i,(a,b) in enumerate(zip(low,high)) if a<u and b>=t] if (r or name=='target') else []
                    item[name]=min(ok) if ok else 0
                    item[name+'_unresolved']=unknown
                summary.append(item)
    return dict(rows=len(res),targets=summary,sim_mismatch=mismatch,max_width=max(t['width'] for t in res))
if __name__=='__main__':
    test()
    res=batch()
    OUT.mkdir(exist_ok=True,parents=True)
    write('finite_intervals.csv',res)
    summary=analyze(res)
    (OUT/'finite_decisions.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)

