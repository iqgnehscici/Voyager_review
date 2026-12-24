"""Six assignments per orbit, locked in protocol/16_orbits.md.
Do not read R scores here. Log only diagnostics until all jobs pass.
"""
from orbit_kernel import *
from orbit_derivatives import direct,forcecheck
from concurrent.futures import ProcessPoolExecutor
import csv,json,sys,os,time
TD=np.array([.0015,.003,.006,.012,.024])
TL=np.array([.03,.09,.15,.30,.60,.99,1.65,2.4,3.6,5.4,7.2,10.8])
dest=Path('data/orbits');dest.mkdir(exist_ok=True,parents=True)
out=Path('results/orbits');out.mkdir(exist_ok=True,parents=True)
def analytic():
    records=[]
    for j in IDS:
        x,h,L,src,r,d1=start(j)
        v=init(j,6)
        for s in [True,False]:
            area,first,gap=direct(x,h,L,src,v,s)
            e,f=forcecheck(x,h,L,s)
            _,st,z=integrate(lib(),x,h,L,v,.003,[0],s)
            gapf=np.linalg.norm(f-z)/np.linalg.norm(f)
            assert abs(e/4096-st[0,0])<1.e-9 and gapf<1.e-10
            assert np.max(np.abs(area[~d1]))==0
            records.append((j,s,int(d1.sum()),gap,abs(e/4096-st[0,0]),gapf))
            np.savez_compressed(dest/f'coeff_{j}_{int(s)}.npz',idx=j,first=first[:,d1],area=area[d1],
                                 src=src,cell=bins(x,L,4)[d1],use=np.where(d1)[0])
    with open('checks/orbit_derivatives.csv','w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('id smooth n direct_vs_area energy force'.split());w.writerows(records)
    print('derivative control max',np.max(np.array(records)[:,3:],axis=0))
def gram(C):
    # shape time,assignment,site,xyz
    H=C.reshape(len(C),6,-1)
    return H@H.swapaxes(-1,-2)
def channels(U,idx):
    U=U-U.mean(1,keepdims=True)
    G=gram(U)
    loc,n=np.unique(idx,return_inverse=True)
    num=np.bincount(n)
    cell=np.zeros((len(num),len(U),6,3))
    np.add.at(cell,n,U.transpose(2,0,1,3))
    cell/=num[:,None,None,None]
    M=gram(U-cell[n].transpose(1,2,0,3))
    P=gram((cell*np.sqrt(num[:,None,None,None])).transpose(1,2,0,3))
    assert np.max(abs(G-M-P))<1.e-9*max(1,np.max(abs(G)))
    return np.stack((G,P,M))
def config(arm):
    if arm.startswith("d"):
        return TD,.000075/(2 if arm.endswith('2') else 1),arm[1]=='s'
    return TL,.0015 if arm=='half' else .003,arm!='sharp'
def filename(job):
    j,a,arm=job
    return dest/f'{arm}_{j}_{a}.npz'
def one(job):
    j,a,arm=job;dst=filename(job)
    if not dst.exists():
        dll=lib();x,h,L,src,r,d1=start(j);v=init(j,a)
        times,dt,smooth=config(arm)
        steps=np.rint(times/dt).astype(int)
        assert np.max(abs(steps*dt-times))<1.e-12
        xs=[];ss=[];invariance=0
        vs=velocities(j,a,v,src,arm)
        for p,vel in enumerate(vs):
            U,stat,f=integrate(dll,x,h,L,vel,dt,steps,smooth)
            if (j,a,p)==(1,0,0) and arm in ('main','sharp'):
                Us,sk,_=integrate(dll,x,h,L,vel,dt,steps,smooth,.22)
                assert Us.tobytes()==U.tobytes(),(arm,"nonlocal rounding",np.max(abs(U-Us)))
                invariance=int(np.max(abs(sk[:,5]-stat[:,5])))
            xs.append(U);ss.append(stat)
        U=np.array(xs).transpose(1,0,2,3)
        ss=np.array(ss)
        k=dict(id=j,draw=a,arm=arm,step=dt,src=src,times=times,stats=ss,skin=invariance,
               vh=hashlib.sha256(vs.tobytes()).hexdigest(),uh=hashlib.sha256(U.tobytes()).hexdigest())
        if a==6:
            # The early direct vectors are stored for an independent pooled check.
            k['direct']=U[:,:,d1]
        else:
            b=bins(x,L,4)
            near=(r>=1.5)&(r<4);far=r>=5
            k['G']=np.stack([channels(U[:,:,flag],b[flag]) for flag in (near,far)])
            D=U[:,:,far];D=D-L*np.rint(D/L)
            k['Z']=np.packbits((D*D).sum(-1)<=.30**2,axis=-1)
            k['names']=b[far].astype(np.uint8)
            k['n']=np.array([near.sum(),far.sum()])
            if j==1 and a==0:
                np.savez_compressed(dest/f'full_{arm}.npz',U=U,b=b,near=near,far=far,L=L)
        tmp=dst.with_suffix('.part.npz'); np.savez_compressed(tmp,**k)
        os.replace(tmp,dst)
    with np.load(dst,allow_pickle=False) as z:
        assert int(z['id'])==j and str(z["arm"])==arm and int(z["draw"])==a
        return dict(id=j,draw=a,arm=arm,skin=int(z["skin"]),vhash=str(z['vh']),uhash=str(z['uh']),
          drift=float(z['stats'][...,3].max()),com=float(z['stats'][...,4].max()),sha256=checksum(dst))
def cases():
    for arm in ('main','sharp','half','tiny'):
        for j in IDS:
            yield j,0,arm
    for arm in ('ds1','ds2','dj1','dj2'):
        for j in IDS:
            yield j,6,arm
    for a in range(1,6):
        for j in IDS:
            yield j,a,'main'
def go(w):
    jobs=list(cases());rows=[];t=time.monotonic()
    print('Starting',len(jobs),'orbits,',len(jobs)*6,'trajectories',flush=True)
    with ProcessPoolExecutor(max_workers=w) as ex:
        for i,d in enumerate(ex.map(one,jobs)):
            rows.append(d)
            if i==0 or (i+1)%8==0:
                print('check',i+1,len(jobs),round(time.monotonic()-t,1),'s','energy',max(r['drift'] for r in rows),
                    'COM',max(r['com'] for r in rows),'skins',sum(r['skin']>0 for r in rows),flush=True)
    assert len(rows)==416 and len(set(r['uhash'] for r in rows))==416
    assert sum(r['skin']>0 for r in rows)==2
    with open('audit/orbit_outputs.csv','w') as f:
        wt=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');wt.writeheader();wt.writerows(rows)
if __name__=='__main__':
    if sys.argv[1]=='forecast': analytic()
    else: go(int(sys.argv[1]))
