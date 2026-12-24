"""Quantify thermalization histories per state and role. No pooling of conditions."""
from pathlib import Path
import numpy as np
from cross_audit import read
from prepare import hsdir
from pilot import csvout
import sys,json
from scipy.stats import t as tstat

def stats(d):
    n=len(d)
    assert n>=3
    m=np.mean(d);sd=np.std(d,ddof=1)
    a=tstat.ppf(.975,n-1)*sd/np.sqrt(n)
    return dict(delta=m,SD=sd,lower95=m-a,upper95=m+a,positive=int((d>0).sum()),negative=int((d<0).sum()))

def run(tag,role):
    assert tag in ('HS55','HS58') and role in ('dev','train','val','test')
    root=Path('results',tag,'quality')
    ls=read(root/f'{role}-starts.csv')
    e=int(tag[2:])/100
    curves=[];deltas=[]
    for q in ls:
        i=int(q['id']);d=hsdir(e,role,i)
        assert not json.loads((d/'nvt.json').read_text())['flags']
        with np.load(d/'nvt.npz')as f:s=f['stats']
        assert len(s)%20==0
        observations=[json.loads(p.read_text())for p in sorted(d.glob('block_*.json'))][-20:]
        assert len(observations)==20
        values={name:np.mean(s[:,col].reshape(20,-1),1) for name,col in [('T',1),('P',2),('Q',6),('FA',7)]}
        for name in ['Sn','Sc','q6','crystal','largest']:
            values[name]=np.array([a[name]for a in observations])
        curves.append(values)
        for name,h in values.items():
            delta=h[-5:].mean()-h[-10:-5].mean()
            if name!='largest':np.testing.assert_allclose(delta,float(q[name+'_diff']),atol=1e-12)
            deltas.append(dict(role=role,id=i,measure=name,first=h[-10:-5].mean(),second=h[-5:].mean(),difference=delta))
    summaries=[];traces=[]
    for name in curves[0]:
        y=np.stack([v[name] for v in curves])
        for j,a in enumerate(y.T):
            traces.append(dict(role=role,measure=name,step=(j+1)*int(float(ls[0]['elapsed']))/20,
                              mean=a.mean(),sd=a.std(ddof=1),n=len(a)))
        x=y[:,-10:-5].mean(1);z=y[:,-5:].mean(1)
        summaries.append(dict(role=role,n=len(x),measure=name,quarter3=x.mean(),quarter4=z.mean(),**stats(z-x)))
    dest=root/'stationarity';dest.mkdir(exist_ok=True)
    for key,data in [('trajectories',traces),('differences',deltas),('summary',summaries)]:
        csvout(dest/f'{role}-{key}.csv',data)
    print(tag,role,[(r['measure'],round(float(r['delta']),5),round(float(r['lower95']),5),round(float(r['upper95']),5)) for r in summaries if r['measure']in ('T','P','Q','FA')])
if __name__=='__main__':
    for role in sys.argv[2:]:run(sys.argv[1],role)
