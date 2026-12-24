"""Held-out analysis of staggered REMD exchanges, protocol/01_rest2.md.
Includes all empty attempts. Matrices here are row-origin, the transpose of the paper's notation.
Vectorized determinants in a cumulative basis. A real archive of computational trajectories.
"""
from pathlib import Path
import json,csv,time,itertools
import numpy as np
from scipy.signal import correlate
LAGS=[1,2,4,8,16,32]
U,V=np.array([(i,j) for i in range(9) for j in range(i+2,9)]).T
SIZES=np.array([U+1,V-U,9-V]).T
RATIO=10./np.prod(SIZES,1)
EQ=np.min(SIZES,axis=1)>=2
WB=(1/SIZES[:,0]+1/SIZES[:,1])*(1/SIZES[:,1]+1/SIZES[:,2])*2
def cumul(P):
    return P.cumsum(axis=-1).cumsum(axis=-2)
def quad(C):
    return C[...,U,U]*C[...,V,V]-C[...,U,V]*C[...,V,U]
def sim(p):
    # output endpoint matrices indexed (..., start phase, lag, origin, destination)
    M=np.tile(np.eye(10),(*p.shape[:-1],2,1,1))
    for i in range(9):
        phase=i%2
        for j in (i,i+1):
            M[...,phase,j,j]-=p[...,i]
            M[...,phase,j,2*i+1-j]=p[...,i]
    cur=M.copy();results=[]
    for step in range(1,max(LAGS)+1):
        if step in LAGS:results.append(cur)
        cur=cur @ (M[...,::-1,:,:] if step%2 else M)
    return np.stack(results,axis=-3)
def cum_from_position(pos):
    # C_xy = sum_{i≤x} 1[p(i)≤y]
    return np.cumsum(pos[...,None]<=np.arange(9),axis=-2,dtype=np.int16)
def validate():
    # Check the formula against direct e2 for random mixtures.
    rng=np.random.default_rng(14799045)
    pos=np.array([rng.permutation(10) for _ in range(35)])
    mat=np.eye(10)[pos]; C=cum_from_position(pos)
    def e2(Y):
        return (np.trace(Y,axis1=-1,axis2=-2)**2-np.einsum('...ij,...ji->...',Y,Y))/2
    delta=RATIO*(quad(C).mean(0)-quad(C.mean(0)))
    for i,(a,b) in enumerate(zip(U,V)):
        cells=np.eye(3)[np.repeat(np.arange(3),SIZES[i])]/np.sqrt(SIZES[i])
        F=cells.T@mat@cells
        assert abs(e2(F).mean()-e2(F.mean(0))-delta[i])<2e-14
    # Enumerate every joint decision in a disjoint half-step.
    for ph in range(2):
        p=rng.uniform(.05,.95,size=9)
        inds=np.arange(ph,9,2); ww=p[inds];EC=0;EQ0=0
        for seq in itertools.product([0,1],repeat=len(inds)):
            ix=inds[np.array(seq,bool)];pm=np.prod(np.where(seq,ww,1-ww))
            pp=np.arange(10);pp[ix],pp[ix+1]=ix+1,ix
            cc=cum_from_position(pp)
            EC+=pm*cc;EQ0+=pm*quad(cc)
        assert np.max(abs(quad(EC)-EQ0))<1e-12
        assert np.max(abs(cumul(sim(p)[ph,0])[:,:9]-EC))<1e-12
    print('Exact disjoint-half-step enumeration and all direct e2 maps verified.')
def moments(a,offset,L):
    T=len(a)//L
    a=a[:T*L].reshape(T,L,9)
    probs=a.mean(axis=1)*2
    jump=np.pad(a,((0,0),(0,0),(0,1)))-np.pad(a,((0,0),(0,0),(1,0)))
    actions=jump+np.arange(10,dtype=np.int8)
    cur=actions.copy()
    dx=np.empty((T,2,len(LAGS),128))
    for t in range(1,max(LAGS)+1):
        if t in LAGS:
            i=LAGS.index(t)
            for ph in range(2):
                cols=cur[:,(ph-offset)%2::2,:]
                # avoid allocating a long movie of first and second moments
                for j in range(0,T,8):
                    pos=cols[j:j+8]
                    m=len(pos); nn=pos.shape[1]
                    flat=pos.astype(np.int32)+10*np.arange(m*10).reshape(m,1,10)
                    dx[j:j+m,ph,i,:100]=np.bincount(flat.ravel(),minlength=m*100).reshape(m,100)/nn
                    dx[j:j+m,ph,i,100:]=quad(cum_from_position(pos)).mean(axis=1)
        if t<max(LAGS):
            cur=np.take_along_axis(actions[:,t:,:],cur[:,:-1,:],axis=-1)
    return probs,dx
def positions(a):
    jump=np.pad(a,((0,0),(0,1)))-np.pad(a,((0,0),(1,0)))
    tr=np.empty((len(a)+1,10),np.int8)
    tr[0]=np.arange(10)
    for i,y in enumerate(jump):
        tr[i+1]=tr[i]+y[tr[i]]
    ac=0.; times=[]; visits=[]
    for s in tr.T:
        z=s-s.mean()
        ac=ac+correlate(z,z,mode='full',method='fft')[len(s)-1:]
        # Full round trips from low to high to low. Dwell at 0 counts from first arrival.
        stops=np.flatnonzero((s==0)|(s==9))
        stops=stops[np.r_[True,np.diff(s[stops])!=0]]
        low=stops[s[stops]==0]
        visits.append(max(0,len(low)-1));times.extend(np.diff(low).tolist())
    ac=ac/ac[0]
    ti=np.flatnonzero(ac[:len(a)//2]<=np.exp(-1))
    return dict(first1e=int(ti[0]) if len(ti) else None,trips=sum(visits),by_replica=visits,
                median_trip=float(np.median(times)) if times else None,p95_trip=float(np.quantile(times,.95)) if times else None)
def stats(vals,pc,pt):
    # x observations B x 2 x 6 x (100+28)
    P=vals[...,:100].reshape(*vals.shape[:-1],10,10);q=vals[...,100:]
    Q=quad(cumul(P))
    conditional=(q-Q)*RATIO
    pooled=(q.mean(1)-quad(cumul(P.mean(1))))*RATIO
    M=sim(pc)
    pool0=(quad(cumul(M)).mean(1)-quad(cumul(M.mean(1))))*RATIO
    return dict(conditional=conditional,pooled=pooled-pool0,
                balanced=conditional[...,EQ],phase_avg=conditional.mean(1),
                mean=P-M,drift=pt-pc,coefficient_lag1=conditional[:,:,0,:]/RATIO),pooled,pool0,P,M
def main():
    validate()
    arc=np.load("data/rest2.npz");a=arc["a"];off=int(arc["offset"])
    N=len(a);b=2*(N//320)
    p0,p1,p2=N//10,4*N//10,N//2
    calibration=a[p0:p1];test=a[p2:]
    summary=dict(b=b,N=N,cal=[p0,p1],eval=[p2,N],blocks=[],cal_trips=positions(calibration),test_trips=positions(test))
    print('trips',summary)
    rows=[];means=[];rate_rows=[]
    for L in [b,2*b,4*b]:
        pc=calibration[:len(calibration)//L*L].reshape(-1,L,9).mean(axis=1)*2
        pt,xx=moments(test,(off+p2)%2,L)
        pt0,pc0=pt.mean(0),pc.mean(0)
        point,pool,ref,Ŝ,Th=stats(xx.mean(0,keepdims=True),pc0[None],pt0[None])
        for e in range(9):rate_rows.append((L,e,pc0[e],pt0[e],pt0[e]-pc0[e]))
        lp=pt0[U]*pt0[V]*(-1.)**(U-V)
        excl=(U-V)%2==1
        assert np.max(np.abs(pool[0,0,excl]/RATIO[excl]-lp[excl]/4))<3e-13
        rng=np.random.default_rng(2601220+L)
        nc,nt=len(pc),len(pt)
        cr=rng.multinomial(nc,np.full(nc,1/nc),1999)/nc
        tr=rng.multinomial(nt,np.full(nt,1/nt),1999)/nt
        mx={k:[] for k in point}
        for j in range(0,1999,48):
            st=tr[j:j+48];va=(st@xx.reshape(nt,-1)).reshape(len(st),*xx.shape[1:])
            noisy=stats(va,cr[j:j+48]@pc,st@pt)[0]
            for k in point:
                mx[k].extend(np.max(np.abs(noisy[k]-point[k]).reshape(len(st),-1),1))
        entry=dict(L=L,nc=nc,nt=nt,metrics={})
        for k,x in point.items():
            d=float(np.max(abs(x)));q=float(np.quantile(mx[k],.95))
            loc=[int(v) for v in np.unravel_index(abs(x[0]).argmax(),x.shape[1:])]
            entry['metrics'][k]=dict(max=d,q=q,lo=max(0,d-q),hi=d+q,loc=loc)
        summary["blocks"].append(entry)
        print(L,nc,nt,{k:[round(item[y],7) for y in ['max','q','lo','hi']] for k,item in entry['metrics'].items()})
        for h,t in enumerate(LAGS):
            for ph in range(2):
                m0=Ŝ[0,ph,h];m1=Th[0,ph,h]
                for i in range(10):
                    for j in range(10):
                        means.append((L,t,ph,i,j,m0[i,j],m1[i,j],m0[i,j]-m1[i,j]))
            for u,(i,j) in enumerate(zip(U,V)):
                dy=pool[0,h,u];dp=ref[0,h,u];dg=point['conditional'][0,:,h,u]
                l1=[dy/RATIO[u],dp/RATIO[u],lp[u]/4,WB[u]*dy/RATIO[u],WB[u]*lp[u]/4] if h==0 else ['']*5
                rows.append((L,t,i,j,int(EQ[u]),dg[0],dg[1],dg.mean(),dy,dp,dy-dp,*l1))
    trip=[summary['cal_trips'],summary['test_trips']]
    valid=(b>=64 and min(len(calibration),len(test))>=max(30*b,48*b) and all(
        a['trips'] and a['first1e'] and max(a['median_trip'],a['first1e'])<4*b for a in trip))
    def verdict(k,margin):
        lows=[e['metrics'][k]['lo'] for e in summary['blocks']]
        highs=[e['metrics'][k]['hi'] for e in summary['blocks']]
        if not valid:return 'insufficient'
        if min(lows)>margin:return 'outside'
        if max(highs)<margin:return 'within'
        return 'unresolved'
    summary.update(valid=bool(valid),primary=verdict('conditional',.002),drift=verdict('drift',.02))
    print('valid',valid,'primary',summary['primary'],'drift',summary['drift'])
    Path('results/rest2.json').write_text(json.dumps(summary,indent=2)+'\n')
    for name,header,data in [
      ('contrast','block lag i j balanced phase0 phase1 avg pooled independent residual cov1 pred_cov1 current_cov1 var1 current_var1',rows),
      ('mean','block lag phase origin target measured predicted discrepancy',means),
      ('rate','block edge calibrated heldout drift',rate_rows)]:
        with open(f'results/rest2_{name}.csv','w') as f:
            out=csv.writer(f);out.writerow(header.split());out.writerows(data)
if __name__=='__main__':main()
