"""After the frozen decision only. Same-record marginal assignments are descriptive."""
from copula import *
from measure import average_graph,score,scorevec
from scipy.optimize import linear_sum_assignment
from pilot import csvout,write_json
from release import collect
from collections import defaultdict

def canonical(u):
    a=np.sum(u**2,axis=-1)
    z=np.lexsort([*u.transpose(2,0,1)[::-1],a],axis=0)
    return np.ascontiguousarray(u[z,np.arange(u.shape[1])])

def assign(v,library):
    # The empirical vectors have already been stripped of all common launch IDs.
    l,n,d=v.shape
    assert library.shape==v.shape
    length=np.argsort(np.argsort(np.sum(v**2,axis=2),axis=0,kind='stable'),axis=0)
    corr=v.transpose(1,0,2)@library.transpose(1,2,0)
    perm=np.stack([linear_sum_assignment(a,maximize=True)[1] for a in corr]).T
    assert np.all(np.sort(perm,axis=0)==np.arange(l)[:,None])
    cols=np.arange(n)
    return library[perm,cols],library[length,cols]

def totals(x,z,L,c,G,g,geo,ggeo,v,vectors=True):
    yield 'raw',scorevec(v,z,c,wantq=False,geo=geo)
    if vectors:
        yield 'cage',scorevec(v,z,c,G,wantq=False,geo=geo)
        h=k.filtered_scores(x,v,L,g)
        yield 'group',score(h,np.zeros(len(g),int),c[g[:,0]],wantq=False,geo=ggeo)

@torch.no_grad()
def one(net,info,fit,folder,key,i,blocks):
    tag=info['tag']
    x,z,L,u,t=collect(int(tag[2:])/100.,key,i,24)
    c=k.cells_at(x,L,3);G=average_graph(x,L,nn=12)
    geo=k.geometry(z,c)
    g=k.groups(x,L,c,10,12)
    ggeo=k.geometry(np.zeros(len(g),int),c[g[:,0]])
    ref=np.arange(len(z))
    library=canonical(u)
    perm=rng('diagnostic-label-check',tag,key,i).permuted(np.broadcast_to(np.arange(len(u))[:,None],u.shape[:2]),axis=0)
    np.testing.assert_array_equal(library,canonical(u[perm,ref]))
    device=next(net.parameters()).device
    law=net(example(x,z,L,None,device,info['auxiliary']))
    sums=defaultdict(list)
    checks=[]
    for name,draws in stochastic(law,fit,x,z,L,c,tag,key,i,256):
        if name=='vector':continue
        path=folder/f'{key}-{i:04}.npz'
        with np.load(path)as f:
            np.testing.assert_array_equal(f[name+'_length'],np.linalg.norm(draws,axis=2).astype('f'))
        for j in range(blocks):
            v=draws[j*24:(j+1)*24]
            a,b=assign(v,library)
            if j==0:
                for expected,actual in zip((a,b),assign(v,canonical(u[perm,ref]))):
                    np.testing.assert_array_equal(expected,actual)
            for label,w in [('generated',v),('vectors',a),('lengths',b)]:
                if label!='generated':
                    np.testing.assert_array_equal(canonical(w),library)
                for view,measure in totals(x,z,L,c,G,g,geo,ggeo,w,label!='lengths'):
                    sums[name,label,view].append([measure['W'].mean(),measure['D'].mean()])
        checks.append(name)
    rows=[]
    assert set(checks)=={'P','S','L','E2','E4'}
    for (arm,match,view),data in sums.items():
        assert len(data)==blocks
        W,D=np.mean(data,axis=0)
        rows.append(dict(id=i,arm=arm,assignment=match,view=view,blocks=blocks,W=W,D=D,Xi=W/D))
    return dict(rows=rows,anti_leakage=True,draw_lengths_equal=True,displacement_samples_equal=True)

def run(tag,repair=False):
    assert tag in ('HS55','HS58')
    if repair:raise ValueError('No model repair')
    from freeze import verify,LOCK,obj
    verify()
    folder=Path('results',tag,'test')
    assert (folder/'receipt.json').exists()
    out=folder/'site-diagnostic';out.mkdir(exist_ok=True)
    root=Path('models',tag)
    info,net=fitted(root)
    pars=json.loads((root/'dependence.json').read_text())
    rows=[];a=time.perf_counter()
    for i in obj(LOCK)[tag]['ids']:
        p=out/f'{i:03}.json'
        if not p.exists():write_json(p,one(net,info,pars,folder,'test',i,10))
        data=json.loads(p.read_text())
        assert data['anti_leakage'] and data['draw_lengths_equal'] and data['displacement_samples_equal']
        rows.extend(data['rows'])
        if i%5==0:print(now(),tag,i+1,'site diagnostics',round(time.perf_counter()-a,1),flush=True)
    csvout(out/'by-start.csv',rows)
    means=[]
    for arm,match,view in sorted(set((q['arm'],q['assignment'],q['view'])for q in rows)):
        s=[r for r in rows if (r['arm'],r['assignment'],r['view'])==(arm,match,view)]
        W,D=np.mean([[r['W'],r['D']] for r in s],axis=0)
        assert len(s)==obj(LOCK)[tag]['n']
        means.append(dict(arm=arm,assignment=match,view=view,starts=len(s),W=W,D=D,Xi=W/D))
    csvout(out/'summary.csv',means)
    print(now(),tag,[(r['assignment'],r['view'],round(r['Xi'],4)) for r in means if r['arm']=='L'])
def check():
    root=Path('models/HS55-dev');info,net=fitted(root)
    fit=json.loads((root/'dependence.json').read_text())
    key,i=info['val'][0]
    ans=one(net,info,fit,Path('results/HS55-dev/val'),key,i,2)
    print('same-record assignment and anti-leakage test',len(ans['rows']),ans['anti_leakage'])
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:run(sys.argv[1])
