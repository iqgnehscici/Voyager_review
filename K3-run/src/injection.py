"""Geometric sensitivity. Artificial fields only, no hard-sphere trajectories."""
import sys,json
from pathlib import Path
import numpy as np
from release import setup,now
from hard import rng
from waves import design
from measure import k,average_graph,scorevec,score,summarize
from pilot import csvout,write_json,aggregate
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix

def smooth(x,L,radius):
    t=cKDTree(x%L,boxsize=L)
    m=t.sparse_distance_matrix(t,radius,output_type='coo_matrix')
    w=(1-m.data/radius)**2
    q=np.sqrt(np.bincount(m.row,weights=w*w,minlength=len(x)))
    a=csr_matrix((w/q[m.row],(m.row,m.col)),shape=m.shape)
    np.testing.assert_allclose(np.asarray(a.multiply(a).sum(1)).ravel(),1.,atol=1e-13)
    return a

def fields(x,L,graph,des,key):
    n=len(x);rep=24
    w=.20*rng(*key,'private').normal(size=(rep,n,3))
    yield 'private',w
    shell,unit,C,S=des
    for m in (1,2,4):
        sel=shell==m
        a,b=rng(*key,'mode',m).normal(size=(2,sel.sum(),rep*3))
        y=C[:,sel]@a+S[:,sel]@b
        y=.20*y.reshape(n,rep,3).transpose(1,0,2)/np.sqrt(sel.sum())
        yield 'half_n2_'+str(m),(w+y)/np.sqrt(2)
        if m==4:yield 'strong_n2_4',.1*w+np.sqrt(.99)*y
    driver=rng(*key,'jump').normal(size=(n,rep))
    for radius,K in graph.items():
        out=(K@driver).T
        yield 'jump_'+str(radius),w*np.where(out>.6,1.,.12)[...,None]
def run(tag,role):
    assert tag in ('HS55','HS58')
    n=12
    if role=='test':
        assert Path('results',tag,role,'receipt.json').exists()
        n=json.loads(Path('locks/confirmatory.json').read_text())[tag]['n']
    else:assert role=='dev'
    out=Path('results',tag,role,'injected')
    out.mkdir(parents=True,exist_ok=True)
    rows=[];checks=[]
    for i in range(n):
        path=out/f'{i:03}.json'
        if not path.exists():
            d,x,z,L=setup(int(tag[2:])/100.,role,i)
            G=average_graph(x,L,nn=12)
            c=k.cells_at(x,L,3);geo=k.geometry(z,c)
            pack=k.groups(x,L,c,10,12)
            gz=np.zeros(len(pack),int);gc=c[pack[:,0]];gg=k.geometry(gz,gc)
            graph={r:smooth(x,L,r)for r in (2.5,4.)}
            base=design(x,L,2)
            results=[];audit=[]
            for j in range(4):
                key=('injected-study',tag,role,i,j)
                for name,u in fields(x,L,graph,base,key):
                    y=k.filtered_scores(x,u,L,pack)
                    if name=='private':white=y.copy()
                    if name.startswith('half_') or name.startswith('strong_'):
                        res=y-(.5 if name.startswith('half_')else .01)*white
                        flips=(np.argsort(y,kind='stable',axis=1)!=np.argsort(white,kind='stable',axis=1)).mean()
                        audit.append(dict(id=i,rep=j,arm=name,ranks_changed=flips,
                                          scaled_error=float(np.max(abs(res))),mean_score=y.mean(),white=white.mean()))
                        if name=='half_n2_1':assert flips==0 and abs(res).max()<1e-10
                    for view,obj in [('raw',scorevec(u,z,c,geo=geo)),('cage',scorevec(u,z,c,G,geo=geo)),
                                     ('group',score(y,gz,gc,geo=gg))]:
                        results.append(dict(id=i,rep=j,arm=name,view=view,**summarize(obj)[0]))
            write_json(path,dict(data=results,checks=audit))
        meta=json.loads(path.read_text())
        rows.extend(meta['data']);checks.extend(meta['checks'])
        if i%10==0:print(now(),tag,role,i+1,'synthetic panels',flush=True)
    csvout(out/'per-panel.csv',rows);csvout(out/'algebra.csv',checks)
    starts=[];means=[]
    for arm,view in sorted(set((v['arm'],v['view']) for v in rows)):
        a=[]
        for i in range(n):
            q=[v for v in rows if (v['arm'],v['view'],v['id'])==(arm,view,i)]
            assert len(q)==4
            a.append(dict(id=i,arm=arm,view=view,**aggregate(q)))
        starts.extend(a)
        means.append(dict(arm=arm,view=view,starts=n,**aggregate(a)))
    csvout(out/'by-start.csv',starts);csvout(out/'summary.csv',means)
    for arm in sorted(set(v['arm'] for v in means)):
        print(tag,role,arm,[(a['view'],round(a['Xi'],5)) for a in means if a['arm']==arm])
if __name__=='__main__':
    run(sys.argv[1],sys.argv[2])
