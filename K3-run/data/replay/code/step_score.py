"""G7 inferential replay from integer statistics. No coordinates or MD library needed."""
from step_exact import Curve, direct,equal,gap,passed,dec,F
import numpy as np
from step_export import table,NS,out,g,H,cr
import math,csv,json,sys
unit=g.C**2*H
CAP=2*g.K*unit
targets=[160,1100]
def match(t,k):
    rng=np.random.default_rng([621423,int(t),int(k),2])
    a=np.array([rng.permutation(12).reshape(6,2) for _ in range(32)])
    i,j=np.triu_indices(12,1)
    lookup=np.zeros((12,12),int)-1;lookup[i,j]=lookup[j,i]=np.arange(66)
    x,y=a.transpose(2,0,1)
    assert np.array_equal(np.sort(a.reshape(32,12),axis=1),np.tile(np.arange(12),(32,1)))
    assert np.min(lookup[x,y])>=0
    return lookup[x,y]
def load(t):
    with np.load(out/f'T{t}.npz',allow_pickle=False) as f:
        ids=f['id'];stars=f['stars'];counts=f['counts'];W=f['W'];K=f['K'];steps=f['steps']
    assert W.shape==(16,27,66) and K.shape==(16,27,2,66)
    assert counts.shape==(16,2,64) and np.all(counts.sum(axis=2)==NS)
    assert steps.tolist()==[10,30,50,100,200,400,550,1200,2400,3600,7200,14400,24400]
    assert np.array_equal(ids,np.arange(16)*25+19)
    assert np.array_equal(stars,[[cr.star(q) for q in h] for h in counts])
    possible=(np.array(NS)**2-(counts**2).sum(axis=2))//2
    assert 0<=K.min() and np.all(K<=possible[:,None,:,None])
    scale=np.array([[int(x)*g.C*(g.C//n) for x,n in zip(z,NS)] for z in stars],dtype=object)
    D=(K.astype(object)*scale[:,None,:,None]).sum(axis=2)
    B=max((possible.astype(object)*scale).sum(axis=1))
    W=W.astype(object)*H
    assert type(W.max())==type(B)==type(D.max())==int and D.max()<=B
    U=np.minimum(W,CAP)
    # Exchangeability in the initial velocity sphere. Uncapped population ratio.
    baseW=(4*possible*(1-1./np.array(NS)**2)/(12*(np.array(NS)-1))).sum(axis=1)
    baseD=(possible.astype(float)*stars/(2*H*np.array(NS))).sum(axis=1)
    base=dict(iid_W=float(baseW.mean()),iid_D=float(baseD.mean()),iid_Xi=float(baseW.mean()/baseD.mean()))
    matrices=[match(t,k) for k in ids]
    def pick(a,s):
        return np.array([b[s,j] for b,j in zip(a,matrices)],dtype=object)
    def inp(arm,idx):
        l=1+arm*len(steps)+idx
        return pick(U,l),pick(D,l),B,CAP
    arr=np.stack([W,U,D,np.minimum(W,3*CAP)],axis=-1)
    clip=np.stack([W>CAP,W>3*CAP],axis=-1)
    Y=arr.astype(float).mean(axis=2)/unit
    V=clip.mean(axis=2)
    return ids,steps,base,inp,Y,V
keys=('W','U','D','U6','Xi','cap','cap6')
def measures(z):
    y=np.asarray(z)
    return np.concatenate((y,y[...,[0,1,3]]/y[...,2,None]),axis=-1)
def jk(v):
    return v.mean(axis=0),np.sqrt(np.sum((v-v.mean(axis=0))**2,axis=0)*((len(v)-1)/len(v)))
def point(a):
    mu=measures(a.mean(axis=0))
    jack=measures((a.sum(0)-a)/(len(a)-1))
    return mu,jk(jack)[1],jack
def diagnostics(t,ids,steps,base,Y,V):
    with (out/'panel.csv').open() as f:panel=[r for r in csv.DictReader(f) if r['T']==t]
    with (out/'inherited.csv').open() as f:old=[r for r in csv.DictReader(f) if r['T']==t]
    assert len(panel)==16*26 and len(old)==16*2*3
    time=[];diff=[];other=[]
    for u in [-1]+list(map(int,steps)):
        data=[]
        for arm in ([0,1] if u>=0 else [-1]):
            l=0 if u<0 else 1+arm*len(steps)+steps.tolist().index(u)
            q=dict(T=t,arm=arm,step=u,time=max(u*.003,0),**base)
            a=Y[:,l,:]
            est,err,jack=point(a)
            data.append((est,jack))
            for i,x in enumerate(keys):q[x]=est[i];q[x+'_jack']=err[i]
            q['clip']=float(V[:,l,0].mean());q['clip6']=float(V[:,l,1].mean())
            if u>=0:
                src=[z for z in panel if int(z['arm'])==arm and int(z['step'])==u]
                assert [int(z['id']) for z in src]==list(ids)
                for x in ['msd','overlap','path']:
                    vals=[float(z[x]) for z in src]
                    q[x]=float(np.mean(vals));q[x+'_jack']=float(np.std(vals,ddof=1)/4)
            time.append(q)
        if u==-1:continue
        delta=data[1][0]-data[0][0]
        se=jk(data[1][1]-data[0][1])[1]
        r=dict(T=t,step=u,time=.003*u)
        for i,x in enumerate(keys):r[x]=delta[i];r[x+'_jack']=se[i]
        r['inherited']=u in (550,24400)
        r['flag']=abs(r['cap'])>.15 if r['inherited'] else None
        diff.append(r)
    for kind in g.KINDS:
        pred=[]
        for arm in [0,1]:
            r=[s for s in old if s['kind']==kind and int(s['arm'])==arm]
            assert [int(s['id']) for s in r]==list(ids)
            val=np.array([[float(y[x]) for x in ('U','S')] for y in r])
            sums=val.sum(0)
            jack=sums-val
            pred.append((sums[0]/sums[1],jack[:,0]/jack[:,1]))
        x=pred[1][0]-pred[0][0]
        other.append(dict(T=t,kind=kind,coarse=pred[0][0],fine=pred[1][0],change=x,
                        jack=jk(pred[1][1]-pred[0][1])[1],flag=abs(x)>.15))
    return time,diff,other
def report():
    curves={};rows=[[],[],[]];inputs={}
    for t in g.STATES:
        ids,steps,base,inp,Y,V=load(t)
        for a,b in zip(rows,diagnostics(t,ids,steps,base,Y,V),strict=True):a.extend(b)
        for arm in (0,1):
            for j,side,name in ([(0,'upper','early'),(12,'lower','cold')] if t=='04685' else [(12,'upper','warm')]):
                d=inp(arm,j)
                inputs[arm,name]=d
                r=curves[arm,name]=Curve(d,side)
                for u in [F(1,100),F(2),F(3),F(8),F(431,157),None if side=='lower' else F(0)]:
                    assert equal(r.val(u),direct(d,side,u))
                assert d[0].shape==(16,32,6)
    ans={}
    for target in targets:
        allpassed=[]
        panel=[]
        for a in (0,1):
            by={}
            for name,z in [('early',2),('cold',2),('warm',3)]:
                r=curves[a,name];x=r.val(F(z))
                by[name]=dict(test=z,side=r.side,B=inputs[a,name][2]/unit,score=dec(x),passed=passed(x,target),
                       interval=r.invert(target),above3=passed(r.val(F(3)),target) if name=='cold' else None)
                allpassed.append(by[name]['passed'])
            by['gap']=gap(curves[a,'cold'],curves[a,'warm'],target)
            allpassed.append(by['gap']['bound'])
            # Cross-check the weakest finite rational interval used, directly from the matched integer arrays.
            for test in ['at0','best','next_test']:
                w=by['gap'].get(test)
                if not w:continue
                l,u=w['worst_interval']
                a1=None if u is None else F(round(100*u)+round(100*w['delta']),100)
                b1=F(round(100*l),100)
                n,d=direct(inputs[a,'cold'],'lower',a1)
                m,f=direct(inputs[a,'warm'],'upper',b1)
                assert dec((n*m,d*f))==w['lower']
            panel.append(dict(arm=a,tests=by))
        assert len(allpassed)==8
        ans[str(target)]=dict(n=8,passed=sum(allpassed),result=panel)
    for k,r in zip(['curve','paired','legacy'],rows):table(out/f'{k}.csv',r)
    body=json.dumps(ans,indent=2,allow_nan=False)+'\n'
    (out/'decision.json').write_text(body)
    print(json.dumps(ans['160'],indent=1))
def test():
    for t in g.STATES:
        assert np.array([match(t,k) for k in range(16)]).shape==(16,32,6)
    x=np.random.default_rng(621426).uniform(.1,1,(16,4))
    mu,v,j=point(x)
    assert np.allclose(x.std(axis=0,ddof=1)/4,v[:4]) and max(abs(j.mean(0)[:4]-x.mean(0)))<1.e-9
    print('G7 jackknife and matching checks passed')
if __name__=='__main__':test() if '--test' in sys.argv else report()

