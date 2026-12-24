"""Within-panel adversary. Preserve the discrete mode amplitudes on actual positions."""
import sys,json,time
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor,cho_solve
import k3_tools as k
from hard import rng
from waves import design,spectrum
from measure import scorevec,grouped,summarize,private,average_graph
from pilot import ka_load,csvout,write_json,aggregate
from release import collect,now
def rotate(x,L,u,key):
    d=design(x,L)
    b,h,c,s=d
    n=len(c);vlen=len(b);ell=len(u);dim=x.shape[1]
    F=np.column_stack((np.ones(n),c,s))
    gram=F.T@F
    factor=cho_factor(gram)
    raw=(u-u.mean(0)).transpose(1,0,2).reshape(n,-1)
    flatten=lambda arr:arr.transpose(1,0,2).reshape(n,-1)
    expand=lambda arr:arr.reshape(n,ell,dim).transpose(1,0,2)
    low=F.T@raw
    rest=raw-F@cho_solve(factor,low)
    phase=rng(*key,'angle').uniform(-np.pi,np.pi,(vlen,1))
    first=low[1:vlen+1];second=low[vlen+1:]
    target=np.vstack((low[:1],first*np.cos(phase)-second*np.sin(phase),second*np.cos(phase)+first*np.sin(phase)))
    new=F@cho_solve(factor,target)
    perm=flatten(private(expand(rest),*key,'shuffle'))
    high=perm-F@cho_solve(factor,F.T@perm)
    spec=spectrum(u,d)
    for name,res in [('intact',rest),('shuffled',high)]:
        a=expand(new+res)+u.mean(0)[None]
        prec=np.abs(F.T@flatten(a-a.mean(0))-target).max()/max(1.,np.abs(target).max())
        err=abs(spectrum(a,d)-spec).max()/max(1.,np.abs(spec).max())
        assert prec<1.e-9 and err<1.e-9 and np.max(abs(a.mean(0)-u.mean(0)))<1.e-8
        yield name,a,dict(relative_moment_error=prec,relative_power_error=err,
            power_removed=1.-(res*res).sum()/(rest*rest).sum(),resolved_variance=1-(rest*rest).sum()/(raw*raw).sum())
def source(tag,state,i):
    if tag=='HSpub':
        from external import hs_load
        x,z,L,u,lag=hs_load(int(state));nn=12;side=12
    elif tag=='GB':
        from external import gb_load
        t,tc,_=state.split('-')
        x,z,L,u,lag=gb_load(t,i,int(tc));nn=6;side=4
    elif tag.startswith('HS'):
        x,z,L,u,lag=collect(float(tag[2:])/100,state,i,24);nn=12;side=3
    else:
        x,z,L,u,lag=ka_load(tag,state,i);nn=0;side=4
    G=average_graph(x,L,nn=nn) if nn else average_graph(x,L,cutoff=1.64*L/16)
    return x,z,L,u,G,k.cells_at(x,L,side)
def execute(tag,state,ids):
    out=Path('results',tag,state,'phases')
    out.mkdir(exist_ok=True,parents=True);data=[];quality=[]
    for count,i in enumerate(ids):
        p=out/f'{i}.json'
        if not p.exists():
            x,z,L,u,G,c=source(tag,state,i)
            rows=[];aux=[]
            for name,a,r in rotate(x,L,u,(tag,state,i,'phases')):
                n=np.linalg.norm(u,axis=2);m=np.linalg.norm(a,axis=2)
                for j in np.unique(z):
                    ix=z==j
                    q=np.quantile(m[:,ix],[.1,.5,.9])/np.quantile(n[:,ix],[.1,.5,.9])
                    aux.append(dict(id=i,arm=name,type=int(j),q10=q[0],q50=q[1],q90=q[2],
                           propensity=np.corrcoef(n[:,ix].mean(0),m[:,ix].mean(0))[0,1],**r))
                for view,stat in [('raw',scorevec(a,z,c)),('cage',scorevec(a,z,c,G)),('group',grouped(x,a,L,c)[0])]:
                    rows.append(dict(id=i,arm=name,view=view,**summarize(stat)[0]))
            write_json(p,dict(aux=aux,rows=rows))
        obj=json.loads(p.read_text())
        quality.extend(obj['aux']);data.extend(obj['rows'])
        if count%32==0:print(now(),tag,state,count+1,flush=True)
    csvout(out/'quality.csv',quality);csvout(out/'starts.csv',data)
    result=[]
    for arm in ('intact','shuffled'):
        for view in ('raw','cage','group'):
            rows=[v for v in data if v['arm']==arm and v['view']==view]
            result.append(dict(arm=arm,view=view,starts=len(rows),**aggregate(rows)))
    csvout(out/'summary.csv',result)
    print(tag,state,'Xi',[(r['arm'],r['view'],round(r['Xi'],5))for r in result],'err',max(r['relative_moment_error']for r in quality),flush=True)
def main(tag):
    if tag in ['HS55','HS58']:
        folder=Path('results',tag,'test')
        assert (folder/'decision.json').exists()
        n=json.loads(Path('locks/confirmatory.json').read_text())[tag]['n']
        execute(tag,'test',range(n))
    elif tag=='HSpub':
        execute(tag,'10000',[1001])
    elif tag.startswith('GB'):
        t=tag[2:]
        tc='40' if t=='23' else '05'
        n=300 if t=='23' else 3000
        execute('GB',f'{t}-{tc}-test',range(n//2+1,n+1))
    else:
        for state in (['04685','056']if tag=='G6'else ['044','056']):
            folder=Path('results',tag,state);assert (folder/'summary.csv').exists()
            ids=sorted(int(a.stem) for a in folder.glob('*.json')if a.stem.isdigit())
            execute(tag,state,ids)
if __name__=='__main__':
    for tag in sys.argv[1:]:main(tag)
