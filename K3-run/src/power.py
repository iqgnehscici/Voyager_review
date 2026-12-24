"""Design simulations. Only validation responses enter the resampling laws.
Vectorized arithmetic is checked against the independent single-trial code.
"""
from pathlib import Path
import json,math,sys,time,os
import numpy as np
import torch
import k3_tools as k
from decisions import indexed,table,data_panel,csvout,write_json
from hard import rng
from functools import lru_cache
device='cuda' if torch.cuda.is_available() else 'cpu'
def dbl(x):
    return torch.as_tensor(x,dtype=torch.float64,device=device)
def tune(x,stress):
    if stress!='dispersion':return x.copy(),0
    m=x.mean(-1,keepdims=True)
    t=m.mean(0)+np.sqrt(2)*(m-m.mean(0))
    return x*np.maximum(t,1.e-5*m)/np.maximum(m,1.e-100),int((t<1.e-5*m).sum())
def panel(panels):
    return tuple(np.stack([p[q] for p in panels]) for q in ('W','D','a1','B_D'))
@lru_cache(8)
def indices(n,l):
    return torch.as_tensor(k.match_indices(n,l),device=device)
@torch.no_grad()
def etest(p,choices,view,stress='base',natural=False,batch=32):
    W,D,a,b=p
    W,nw=tune(W,stress);D,nd=tune(D,stress)
    # Respect each geometry's upper bound even in the variance stress.
    high=D.max(1)>b
    D=D/np.maximum(1,D.max(1)/b)[:,None]
    n=choices.shape[1];l=int(np.rint(.5+np.sqrt(.25+2*W.shape[-1])))
    assert l*(l-1)//2==W.shape[-1]
    idx=indices(n,l)
    w,d=dbl(W),dbl(D)
    if view=='raw':cut=a[choices].max(1)*(1. if natural else (1.10/.90))
    else:cut=np.ones(len(choices))
    budget=b[choices].max(1)
    result=[]
    for j in range(0,len(choices),batch):
        sl=slice(j,j+batch)
        i=torch.as_tensor(choices[sl],device=device)
        u=dbl(cut[sl])[:,None,None];B=dbl(budget[sl])[:,None,None]
        v=w[i];den=d[i]
        if stress=='signal':
            a0=dbl(a[choices[sl]].max(1))[:,None,None] if view=='raw' else 1.
            excess=(v-a0*den).mean(-1,keepdim=True)
            v=v-.25*torch.where(excess>0,v-a0*den,0.)
        y=(v/u-den)/B
        h=torch.gather(y,2,idx.flatten(1).unsqueeze(0).expand(len(i),-1,-1)).reshape(len(i),*idx.shape).clamp(min=-1.)
        terms=[(torch.logsumexp(torch.log1p(beta*h).sum(-1),-1)-np.log(idx.shape[1])).sum(1) for beta in (.25,.5,.9,1.)]
        result.append((torch.logsumexp(torch.stack(terms,1),1)-np.log(4)).cpu().numpy())
    return np.concatenate(result),dict(positive_clips=nw+nd,upper_clips=int(high.sum()))
@lru_cache(6)
def boot(n,b):
    units=np.random.default_rng(231208).integers(n,size=(b,n))
    freq=np.bincount((units+n*np.arange(b)[:,None]).ravel(),minlength=n*b)
    return dbl(freq.reshape(b,n)/n)
@torch.no_grad()
def student(x,coeff,b=20000,alpha=.01,batch=32):
    num,n,d=x.shape
    assert np.all(x>0.) and np.isfinite(x).all() and not sum(coeff)
    # One multiplication produces bootstrap averages of all first and second moments.
    mtrx=boot(n,b)
    p,q=torch.triu_indices(d,d,device=device)
    co=dbl(coeff);weight=co[p]*co[q]*(1+(p!=q).double())
    result=[]
    for j in range(0,num,batch):
        t=dbl(x[j:j+batch])
        scale=t.mean(1,keepdim=True)
        y=t/scale
        theta=torch.log(scale[:,0])@co
        se=(y@co).std(dim=1)/math.sqrt(n)
        expanded=torch.cat([y,y[:,:,p]*y[:,:,q]],dim=-1)
        mom=(mtrx@expanded.transpose(0,1).reshape(n,-1)).reshape(b,len(t),-1).transpose(0,1)
        f=mom[:,:,:d];shift=(torch.log(f)@co)
        v=((mom[:,:,d:]/(f[:,:,p]*f[:,:,q]))@weight)/(n-1)
        # Degenerate bootstrap => inconclusive. Detect exact one-row bootstrap samples as well.
        invalid=((v<=1.e-28).any(1))|(se<=1.e-14)
        piv=shift/torch.sqrt(v.clamp_min(1.e-28))
        lo,hi=torch.quantile(piv,dbl([alpha,1-alpha]),dim=1)
        r=torch.stack([theta,theta-hi*se,theta-lo*se],1).exp()
        r[invalid,1:]=float('nan')
        result.append(r.cpu().numpy())
    return np.concatenate(result)
def rate(arr):
    n=len(arr);rate=float(np.mean(arr))
    return dict(rate=rate,mcse=np.sqrt(rate*(1-rate)/n),passed=int(arr.sum()),studies=n)
def empirical(records,files,ns,nstud,b=20000):
    output=[];misc={}
    mat=table(records)
    blocks={v:panel(data_panel(records,files,v)) for v in ('raw','group')}
    totals={(a,v,z):np.array([r[z] for r in rows],float) for (a,v),rows in mat.items() for z in ('W','D')}
    # Each stress study starts from exactly the same measured validation summaries.
    for original in totals.values():original.setflags(write=False)
    for v,pan in blocks.items():
        for key,column in zip(('W','D'),pan):
            np.testing.assert_allclose(totals['MD',v,key],column.mean(1),atol=1.e-12,rtol=1.e-13)
    for n in ns:
        ids=rng('power-design',n).integers(len(records),size=(nstud,n))
        for stress in ('base','signal','dispersion'):
            t=time.perf_counter()
            key=stress+'-'+str(n)
            signals={};clip={};A={}
            for view,pan in blocks.items():
                loge,clip[view]=etest(pan,ids,view,stress=stress)
                signals[view]=loge>math.log(100)
            clipped=0
            for z,values in totals.items():
                y,c=tune(values[:,None],stress)
                A[z]=y.ravel()
                assert not np.shares_memory(values,A[z])
                clipped+=c
            clip['means_positive']=clipped
            if stress=='dispersion' and clip['raw']['upper_clips']>0:
                dd=tune(blocks['raw'][1],stress)[0]
                A['MD','raw','D']=(dd/np.maximum(1,dd.max(1)/blocks['raw'][3])[:,None]).mean(1)
            if stress=='signal':
                # Stress only the excess of MD over the local average of E2 and E4 in the cage contrast.
                target=.5*sum(A[a,'cage','W']/A[a,'cage','D'] for a in ['E2','E4'])*A['MD','cage','D']
                A['MD','cage','W']-=.25*np.maximum(0.,A['MD','cage','W']-target)
            for name in ('E2','E4'):
                cols=[('MD','cage','W'),('MD','cage','D'),(name,'cage','W'),(name,'cage','D')]
                x=np.stack([A[q] for q in cols],-1)[ids]
                conf=student(x,[1,-1,-1,1],b)
                signals[name]=conf[:,1]>1.20
            signals['physics']=np.logical_and.reduce(list(signals.values()))
            for view in ('raw','cage','transfer'):
                if ('L',view,'W') not in A:continue
                margin=.15 if view=='transfer' else .1
                for q in ('W','D'):
                    x=np.stack([A['L',view,q],A['MD',view,q]],axis=-1)[ids]
                    if stress=='signal' and view=='raw' and q=='W':
                        # Same per-roster maximum and same start weights as the e-test above.
                        target=blocks['raw'][2][ids].max(1)[:,None]*A['MD','raw','D'][ids]
                        x[:,:,1]-=.25*np.maximum(0.,x[:,:,1]-target)
                    conf=student(x,[1,-1],b)
                    signals[view+q]=(conf[:,1]>1-margin)&(conf[:,2]<1+margin)
            signals['L']=np.logical_and.reduce([signals[v+q] for v in ('raw','cage') for q in ('W','D')])
            if 'transferW' in signals:signals['transfer']=signals['transferW']&signals['transferD']
            signals['joint_available']=np.logical_and.reduce(list(signals.values()))
            misc[key]=dict(clipping=clip,seconds=time.perf_counter()-t)
            for name,indicator in signals.items():
                output.append(dict(n=n,stress=stress,claim=name,**rate(indicator)))
            print('design',key,'s',round(misc[key]['seconds'],1),{k:round(v.mean(),4) for k,v in signals.items()},flush=True)
    return output,misc

def simulate_controls(case,replicas=8):
    """A finite library of new i.i.d. 24-launch panels, no calibration trajectories."""
    from assess import fitted,load_data,example,stochastic
    from measure import scorevec,grouped
    info,net=fitted(Path('models')/case)
    tag=info['tag'];fit=json.loads(Path('models',case,'dependence.json').read_text())
    assert not any(role=='test' for role,i in info['val'])
    samples={}
    for role,i in info['val']:
        x,z,L,u,t=load_data(tag,role,i)
        c=k.cells_at(x,L,3);geo=k.geometry(z,c)
        with torch.no_grad():
            law=net(example(x,z,L,None,next(net.parameters()).device,info['auxiliary']))
            for label,gen in stochastic(law,fit,x,z,L,c,tag,role+'-power',i,24*replicas):
                if label=='vector':continue
                for r,block in enumerate(np.split(gen,replicas)):
                    def push(l,b):
                        samples.setdefault((l,'raw'),[]).append(scorevec(b,z,c,geo=geo,wantq=False))
                        samples.setdefault((l,'group'),[]).append(grouped(x,b,L,c)[0])
                    push(label,block)
                    if label=='P':
                        field=k.basis(x,L)
                        co=rng('injected-E1',tag,role,i,r).normal(size=(24,field.shape[1],x.shape[1]))
                        push('P+E1',block+.075*(field@co))
                        a=samples['P','group'][-1];b=samples['P+E1','group'][-1]
                        assert np.array_equal(a['W'],b['W']) and np.array_equal(a['D'],b['D'])
        print('control library',role,i,flush=True)
    return {key:panel(items) for key,items in samples.items()}
def controls(lib,ns,nstud):
    nd=len(lib['P','raw'][0])
    output=[]
    for n in ns:
        ids=rng('power-control',n).integers(nd,size=(nstud,n))
        for (arm,view),p in lib.items():
            if view=='raw' and arm=='P+E1':continue
            if view=='group' and arm=='S':continue
            natural=arm in ('P','S','P+E1')
            e,cl=etest(p,ids,view,natural=natural)
            assert cl=={'positive_clips':0,'upper_clips':0}
            output.append(dict(n=n,arm=arm,view=view,cut=('one' if view=='group' else ('a1' if natural else '1.10a1/.90')),
                               median_log_e=float(np.median(e)),**rate(e>math.log(100))))
        print('synthetic studies',n,'done',flush=True)
    return output
def check():
    print('device',device)
    gen=rng('verify-numerics')
    for n in (40,80,120,160):
        x=gen.lognormal(size=(4,n,4),sigma=.4)
        for cf in ([1,-1,-1,1],[1,-1]):
            a=x[:,:,:len(cf)]
            est=student(a,cf,b=20000)
            check=np.array([list(k.paired_log_interval(row,cf).values())for row in a])
            np.testing.assert_allclose(est,check,atol=1.e-9)
            print('studentized',n,cf,'max error',abs(est-check).max(),flush=True)
        W=gen.lognormal(size=(16,276));D=gen.uniform(.4,1.8,(16,276))
        p=W,D,gen.uniform(1.9,2.2,16),gen.uniform(2,3,16)
        choices=gen.integers(16,size=(6,n))
        vals,_=etest(p,choices,'raw')
        direct=[k.log_evalue((W[idx]/((1.10/.9)*p[2][idx].max())-D[idx])/p[3][idx].max(),k.match_indices(n,24)) for idx in choices]
        np.testing.assert_allclose(vals,direct,atol=1.e-9)
        print('loge',n,'max error',abs(vals-direct).max(),flush=True)
if __name__=='__main__':
    torch.set_num_threads(1)
    if sys.argv[1]=='check':check()
    else:
        case=sys.argv[1];scope=sys.argv[2] if len(sys.argv)>2 else 'all'
        folder=Path('results',case,'val')
        nstud=int(sys.argv[3]) if len(sys.argv)>3 else 2000
        ns=[40,80,120,160]
        target=Path('results',case,'design' if nstud==2000 else 'debug-design')
        target.mkdir(exist_ok=True,parents=True)
        if scope in ('all','data','reverse'):
            rec,files=indexed(folder)
            assert len(rec)==16 or nstud!=2000
            rows,misc=empirical(rec,files,ns[::-1] if scope=='reverse'else ns,nstud)
            if scope=='reverse':
                import csv,hashlib
                path=target/'power.csv'
                with path.open(encoding='utf8') as f:ref=list(csv.DictReader(f))
                csvout(target/'power-descending.csv',rows)
                with (target/'power-descending.csv').open(encoding='utf8') as f:rev=list(csv.DictReader(f))
                key=lambda r:(int(r['n']),r['stress'],r['claim'])
                assert len(rev)==len(ref)==168 and sorted(ref,key=key)==sorted(rev,key=key)
                write_json(target/'order-check.json',dict(records=len(ref),equal=True,studies=nstud,
                   digest=hashlib.sha256(path.read_bytes()).hexdigest(),code_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()))
                print('All',len(ref),'power rows agree exactly in reverse order',flush=True)
            else:
                csvout(target/'power.csv',rows);write_json(target/'audit.json',misc)
        if scope in ('all','models'):
            lib=simulate_controls(case,8 if nstud==2000 else 2)
            csvout(target/'controls.csv',controls(lib,ns,nstud))

