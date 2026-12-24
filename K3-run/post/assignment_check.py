"""Validation-only sensitivity of the finite assignment. Run after both test decisions."""
from site_diagnostic import canonical,assign,totals,collect,average_graph,example,fitted,stochastic,csvout
from pathlib import Path
from collections import defaultdict
import numpy as np
import torch,json,sys,hashlib
import k3_tools as k
from prepare import digest,now
from freeze import verify
def obtain(law,fit,x,z,L,c,tag,key,i):
    d={}
    for name,a in stochastic(law,fit,x,z,L,c,tag,key,i,256):
        if name in ['P','L']:d[name]=a
        if name=='L':break
    assert len(d)==2
    return d
def by_lengths(target,independent):
    rank=np.argsort(np.argsort(np.sum(target**2,axis=2),axis=0,kind='stable'),axis=0)
    chosen=canonical(independent)[rank,np.arange(target.shape[1])]
    np.testing.assert_array_equal(canonical(chosen),canonical(independent))
    return chosen
@torch.no_grad()
def single(tag,i,info,net,fit):
    x,z,L,u,t=collect(int(tag[2:])/100.,'val',i,24)
    assert info['val'][i]==['val',i]
    c=k.cells_at(x,L,3);G=average_graph(x,L,nn=12)
    geo=k.geometry(z,c);g=k.groups(x,L,c,10,12)
    ggeo=k.geometry(np.zeros(len(g),int),c[g[:,0]])
    law=net(example(x,z,L,None,next(net.parameters()).device,info['auxiliary']))
    target=obtain(law,fit,x,z,L,c,tag,'val',i)['L']
    with np.load(f'results/{tag}/val/val-{i:04}.npz',allow_pickle=False)as f:
        np.testing.assert_array_equal(f['L_length'],np.linalg.norm(target,axis=-1).astype('f'))
    target=target[:240]
    refs=obtain(law,fit,x,z,L,c,tag,'post-assignment-reference',i)
    refs={k0:v[:240]for k0,v in refs.items()}
    def finger(a):return hashlib.sha256(a.tobytes()).hexdigest()
    assert len({finger(v)for v in [*refs.values(),target]})==3
    wide={key:by_lengths(target,v)for key,v in refs.items()}
    bins=defaultdict(list)
    def measure(w,key,method):
        for view,m in totals(x,z,L,c,G,g,geo,ggeo,w,method not in ('rank24','rank240')):
            bins[key,method,view].append([m['W'].mean(),m['D'].mean()])
    for b in range(10):
        take=slice(24*b,24*(b+1))
        v=target[take]
        identity=assign(v,canonical(v))
        for a in identity:np.testing.assert_array_equal(v,a)
        measure(v,'none','original')
        for key,values in [*refs.items(),('MD',u)]:
            lib=canonical(values if key=='MD' else values[take])
            vector,scalar=assign(v,lib)
            np.testing.assert_array_equal(canonical(vector),lib)
            np.testing.assert_array_equal(canonical(scalar),lib)
            measure(scalar,key,'rank24')
            measure(vector,key,'vector24')
            if key!='MD':measure(wide[key][take],key,'rank240')
    rows=[]
    for (k0,k1,v),lst in sorted(bins.items()):
        assert len(lst)==10
        w,d=np.mean(lst,axis=0)
        rows.append(dict(id=i,library=k0,method=k1,view=v,W=w,D=d,Xi=w/d))
    return dict(tag=tag,validation=i,target=finger(target),P=finger(refs['P']),L=finger(refs['L']),MD=finger(u),rows=rows)
def run(tag):
    assert tag in ('HS58','HS55')
    src=Path('models')/tag
    out=Path('results/assignment')/tag;out.mkdir(parents=True,exist_ok=True)
    info,net=fitted(src)
    fit=json.loads((src/'dependence.json').read_text())
    rows=[];seen=set()
    for i in range(16):
        p=out/f'{i:02}.json'
        if not p.exists():
            data=single(tag,i,info,net,fit)
            p.write_text(json.dumps(data,indent=1,allow_nan=False))
        data=json.loads(p.read_text())
        assert data['validation']==i and data['tag']==tag
        seen.update(data[k0] for k0 in ('target','P','L','MD'))
        rows+=data['rows']
        if i%4==0 or i==15:print(now(),tag,i+1,'validation structures checked',flush=True)
    assert len(seen)==64
    csvout(out/'starts.csv',rows)
    summary=[]
    ix=np.random.default_rng(231249).integers(16,size=(20000,16))
    def make(keys):
        values=np.array([[q['W'],q['D']]for q in rows if (q['library'],q['method'],q['view'])==keys])
        assert values.shape==(16,2)
        A=np.vstack((values.mean(0),values[ix].mean(1)))
        return np.c_[A,A[:,0]/A[:,1]]
    for lib,m,v in sorted({(q['library'],q['method'],q['view'])for q in rows}):
        y=make((lib,m,v));ref=make(('none','original',v));t=y/ref
        low,high=np.quantile(t[1:],[.025,.975],axis=0)
        row=dict(library=lib,method=m,view=v)
        for j,name in enumerate(['W','D','Xi']):
            row[name]=y[0,j];row[name+'_ratio']=t[0,j];row[name+'_low']=low[j];row[name+'_high']=high[j]
        summary.append(row)
    csvout(out/'summary.csv',summary)
    print(tag,[(q['method'],q['view'],round(q['Xi_ratio'],4))for q in summary if q['library']=='L'],flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled.')
    assert Path('results/heldout.json').exists()
    verify()
    for tag in sys.argv[1:]:run(tag)
