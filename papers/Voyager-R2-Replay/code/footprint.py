"""Consequences of fixed earlier lower endpoints, using initial occupancy only.
Archive temperatures use G1 weighting. Equal index weights give a sensitivity row.
No outcome selection, new tests, or launch-level data used in this calculation.
"""
from pathlib import Path
from fractions import Fraction as F
import itertools,json
import numpy as np
from rank_cross import star,H
from rank_analysis import grid
ROOT=Path("results")

def geometry(h):
    L=[star(a) for a in h]
    c=[max(F(int(a[b])*H,int(a.sum())*l) for a,l in zip(h,L) if l) for b in range(h.shape[1])]
    M=max(sum(F(int(a[b])*H,l) for a,l in zip(h,L) if l) for b in range(h.shape[1]))
    return sum(c),max(c),M

def direct():
    # Exact unions compared with their range bound and the column matrix
    # in a heterogeneous example, for every nonempty subset of sites.
    h=np.array([[3,1,0,1],[1,0,2,1]])
    pairs=[]
    d=h.shape[1]
    I=np.eye(d)
    sites=[]
    for a,q in enumerate(h):
        first=len(sites)
        sites.extend(np.repeat(np.arange(d),q).tolist())
        L=star(q)/H
        for i,j in itertools.combinations(range(first,len(sites)),2):
            if sites[i]!=sites[j]:
                pairs.append((i,j,(I[sites[i]]-I[sites[j]])/np.sqrt(q.sum()*L)))
    L,B,M=map(float,geometry(h))
    checks=0
    for u in range(1,1<<len(sites)):
        A=[i for i in range(len(sites)) if u & (1<<i)]
        r=np.bincount([sites[i] for i in A]).max()
        edges=np.stack([v for i,j,v in pairs if i in A or j in A])
        gram=edges.T@edges
        raw=0
        for a,q in enumerate(h):
            first=int(h[:a].sum())
            m=np.bincount([sites[i] for i in A if first<=i<first+q.sum()],minlength=d)
            raw=raw+(np.outer(m,q)+np.outer(q,m)-np.outer(m,m))/(q.sum()*star(q)/H)
        assert np.max(np.abs(np.diag(raw.sum(axis=1))-raw-gram))<1e-13
        assert np.linalg.eigvalsh(gram)[-1]<min(len(A),r*L+len(A)*B,M)+1e-12
        checks+=1
    for d,m,r in itertools.product([2,3,8,64],[3,11,40],[1,2,3]):
        assert star([m]*d)==H
        A=np.full((d,d),(2*m*r-r*r)/(m*d))
        E=np.linalg.eigvalsh(np.diag(A.sum(axis=1))-A)
        assert abs(E[0])<1e-12 and max(abs(E[1:]-(2*r-r*r/m)))<1e-12
    return checks

def report(h,endpoints):
    geom=list(map(geometry,h))
    d=h.shape[-1]
    M=max(m for l,b,m in geom)
    def a(r,t):
        return min(M,t,max(r*l+t*b for l,b,m in geom))
    def fmt(x,up=True):
        z=(x*H).__ceil__() if up else (x*H).__floor__()
        return f"{z//H}.{z%H:06d}"
    A=a(1,d)
    out=dict(starts=len(h),M=fmt(M),max_L=fmt(max(l for l,b,m in geom)),
             max_beta=fmt(max(b for l,b,m in geom)),one_per_cell=fmt(A),
             coefficients={str(r):[fmt(a(r,t)) for t in range(1,d*r+1)] for r in [1,2,3]})
    for name,x in endpoints.items():
        x=F(str(x))
        assert x>A
        def cutoff(r):
            f=min((x-r*l)//b for l,b,m in geom)
            n=min(int(r*d),max(int(x),int(f)))
            assert a(r,n)<=x and (n==d*r or a(r,n+1)>x)
            return n
        out[name]=dict(endpoint=fmt(x),max_excluded_s=[cutoff(r) for r in (1,2,3)],
                   cond=fmt((1-A/x)/(1-A/M),False),joint_error=fmt((x-A)/(x+A),False),
                   matched_shortfall=fmt(1-A/x,False))
    return out

def main():
    out={"direct_subsets":direct()}
    for t in ("04685","056"):
        with np.load(ROOT/f"ranks/T{t}.npz") as z:
            h=np.stack([[np.bincount(grid(c,4)[sp==a],minlength=64) for a in range(2)]
                        for c,sp in zip(z['cells8'],z['species'])])
        I=json.loads((ROOT/"crosspairs/decision.json").read_text())["inversion"]
        out["G6_"+t]=report(h,{k:I[k]["lo"] for k in ("120","940")} if t=="04685" else {})
    for t in ("044","056"):
        with np.load(ROOT/f"reserved/T{t}.npz") as z:
            h=z["h"]
            assert np.array_equal(np.array([[star(u) for u in row] for row in h]),z["l"])
        I=json.loads((ROOT/"reserved/inference.json").read_text())[0]["tests"][0]
        assert I["kind"]=="Xi"
        out["G8_"+t]=report(h,{k:I[k]["lo"] for k in ("G1","uniform")} if t=="044" else {})
    (ROOT/"footprint.json").write_text(json.dumps(out,indent=1)+"\n")
    for k,v in out.items():
        print(k, v if type(v)==int else {w:t for w,t in v.items() if w!="coefficients"})

if __name__=="__main__":main()
