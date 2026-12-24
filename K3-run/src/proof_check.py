"""Reproducible finite checks of the spatial envelope, wave cancellation and a cage counterexample."""
import numpy as np
import itertools, json
from measure import scorevec,score,k,grouped,average_graph,relative,seed,rng
from release import setup
from prepare import asjson
from pathlib import Path
def cage_demo(d):
    m=13 if d==3 else 7
    x=rng('clusters',d).normal(scale=.06,size=(2*m,d))
    x+=1.;x[m:,0]+=2.
    L=4.;z=np.zeros(len(x),int)
    c=k.cells_at(x,L,2)
    G=average_graph(x,L,nn=m-1)
    ang=2*np.pi*np.arange(m)/m
    u=np.zeros((2,2*m,d));u[:,m:,0]=np.sin(ang);u[:,m:,1]=np.cos(ang)
    u[1,0,0]=2*m
    result=[]
    for graph in [None,G]:
        s=scorevec(u,z,c,graph)
        result.append([s['W'][0],s['D'][0],s['W'][0]/s['D'][0],s['a1']])
    assert np.allclose([result[0][2],result[1][2]],[1,m])
    return result
def lap_test():
    best=0.;trials=0
    for b in [2,3,4]:
        for counts in itertools.product([0,1,3],repeat=2*b):
            a=np.array(counts).reshape(2,b)
            if (a.sum(0)==0).any() or min((a>0).sum(1))<2:continue
            z=np.repeat(np.repeat([0,1],b),a.ravel())
            c=np.repeat(np.tile(np.arange(b),2),a.ravel())
            geo=k.geometry(z,c)
            for state in itertools.product(*[[None]+np.flatnonzero(a[:,j]).tolist()for j in range(b)]):
                h=sum(i!=None for i in state)
                if h==0:continue
                mat=np.zeros((b,b))
                for t in range(2):
                    v=np.array([int(q==t)for q in state])
                    w=(np.outer(a[t],v)+np.outer(v,a[t])-np.outer(v,v))/(geo['lam'][t]*a[t].sum())
                    mat+=np.diag(w.sum(1))-w
                top=np.linalg.eigvalsh(mat)[-1]
                limit=k.reach_ceiling(geo,h)
                assert top<=limit+1e-12
                best=max(best,top/limit);trials+=1
    return dict(sets=trials,max_ratio=best)
def field_test():
    _,x,z,L=setup(.55,'dev',0)
    c=k.cells_at(x,L,3)
    packs=k.groups(x,L,c,10,12)
    gen=rng('field-test')
    a=gen.normal(size=(16,len(x),3))
    y=k.filtered_scores(x,a,L,packs)
    # Different, residual-dependent coefficients in every group, stronger than a global field.
    amp=gen.normal(size=(16,len(packs),7,3))*2+a[:,packs[:,:7]]
    v=a.copy();v[:,packs]+=k.basis(x,L)[packs]@amp
    y1=k.filtered_scores(x,v,L,packs)
    err=np.max(abs(y1-y));flips=int((y.argsort(1)!=y1.argsort(1)).sum())
    assert err<1.e-9 and not flips
    # Deliberately misspecified second harmonic must not be erased.
    miss=k.filtered_scores(x,a+np.sin(x*4*np.pi/L)[None],L,packs)
    assert np.max(abs(miss-y))>1e-4
    return dict(max_error=err,changed_ranks=flips,second_harmonic_max=np.max(abs(miss-y)),groups=len(packs))
if __name__=='__main__':
    results=dict(twoD=cage_demo(2),threeD=cage_demo(3),field=field_test())
    print(results,flush=True)
    results['laplacian']=lap_test()
    asjson(Path('results/proof-tests.json'),results)
    print(results['laplacian'],flush=True)
