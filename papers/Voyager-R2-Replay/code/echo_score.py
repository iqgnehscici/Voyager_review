"""T38c. Joint exact Clopper--Pearson intervals for 64 crossing frequencies."""
from echo_core import OUT,dump,save,np
import pandas as pd
from scipy.stats import beta
def main():
    tab=pd.read_csv(OUT/'cases.csv')
    seq=pd.read_csv(OUT/'sequences.csv')
    assert len(tab)==16 and len(seq)==16*4*512
    assert (seq['first']<=seq.L).all() and (seq['first']>=0).all()
    raw=seq.pivot(index=['case','seq'],columns='L',values='first').to_numpy()
    assert (raw==np.where(raw==0,0,raw[:,-1,None])).all()
    assert np.array_equal(raw,(raw[:,-1,None]<=np.array([64,256,1024,4096]))*raw[:,-1,None])
    scores=[]; moment=[]; alarms=[]
    for (k,L),d in seq.groupby(['case','L']):
        z=tab.loc[k]
        s=int((d['first']>0).sum());b=len(d)
        assert b==512 and d.seq.nunique()==512
        err=.025/64
        lo=0 if s==0 else beta.ppf(err,s,b-s+1)
        hi=1 if s==b else beta.isf(err,s+1,b-s)
        primary=z['name'] in ('line16_10','aligned_U') and L==1024
        alarm=z.truth=='swap' and lo>.05
        scores.append(dict(name=z['name'],truth=z.truth,L=L,cross=s,rate=s/b,lo=lo,hi=hi,
                          primary=primary,hit=int(lo>.8) if primary else '',alarm=int(alarm)))
        if alarm:alarms.append([z['name'],int(L)])
        for key,t,a,nb in [('F',z.F,d.sF,d.nF),('R',z[z.kind],d.sR,L-d.nF),
                         ('F2',2-1/z.n,d.ssF,d.nF),('R2',1,d.ssR,L-d.nF),
                         ('W2',6-2/z.n,4*(d.ssF+d.ssR),np.full(b,L))]:
            res=(a-t*nb)/np.mean(nb)
            se=np.std(res,ddof=1)/np.sqrt(b)
            score=res.mean()/se if se else 0
            test=abs(score) if key in ('F','R') else score
            moment.append(dict(name=z['name'],L=L,stat=key,pred=t,bound=int('2' in key),
                           est=a.sum()/np.sum(nb),se=se,z=score,flag=int(test>5)))
    save('scored',scores);save('moments',moment)
    summ=dict(pass_primary=all(v['hit'] for v in scores if v['primary']),
              primary=[v for v in scores if v['primary']],alarms=alarms,
              moment_flags=[v for v in moment if v['flag']],
              maximum_abs_se=max(abs(v['z']) for v in moment if not v['bound']))
    dump('score',summ)
    print(summ)
    print(pd.DataFrame(scores).pivot(index='name',columns='L',values='cross'))
if __name__=='__main__':main()
