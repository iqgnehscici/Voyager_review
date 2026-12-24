"""Reduce each orbit to an offline record after verifying the pre-flight manifest.
Dynamical reruns need source coordinates, but this compact replay does not.
"""
from orbit_run import *
import sys
def verify():
    for ln in Path('audit/orbit_pre.sha256').read_text().splitlines():
        old,p=ln.split(maxsplit=1);assert checksum(p)==old,p
    with open("audit/orbit_outputs.csv") as f:
        rows=list(csv.DictReader(f))
    expected=list(cases())
    for r,job in zip(rows,expected,strict=True):
        assert checksum(filename(job))==r['sha256'],job
        assert float(r['drift'])<.002 and float(r['com'])<1.e-6
    return rows
def early():
    # A vector per direct neighbor, centered energy and its two initial-condition predictions.
    # Recompute all projections, thus rounding affects only observed displacement calculations.
    ix=[]; names=[];alt=[]; area=[]; energy=[]; first=[]; Cfirst=[]; Cenergy=[]
    for j in IDS:
        with np.load(dest/f'coeff_{j}_1.npz') as z:
            ix.extend([j]*len(z["cell"]));names.extend(z['cell'])
        aw=[]; fw=[];cw=[]; ObsA=[]; ObsE=[]; ObsC=[]
        for smooth,mode in [(1,'ds'),(0,'dj')]:
            with np.load(dest/f'coeff_{j}_{smooth}.npz') as z:
                c=z['cell']
                aw.append(z['area'])
                fw.append(np.mean(np.sum(z['first']**2,axis=-1),axis=0))
                cw.append(np.mean(np.sum(channels0(z['first'],c)**2,axis=-1),axis=0))
            for d in (1,2):
                with np.load(filename((j,6,mode+str(d)))) as z:
                    U=z['direct']
                    A=np.einsum('j,tjmk->tmk',SGN/6,U)
                    W=U-U.mean(1,keepdims=True)
                    E=(W**2).sum(-1).mean(axis=1)
                    assert np.max(abs(A-(U[:,:3].sum(1)-U[:,3:].sum(1))/6))<1.e-15
                    ObsA.append(A); ObsE.append(E)
                    ObsC.append(np.array([(channels0(w,c)**2).sum(-1).mean(0) for w in W]))
        alt.append(np.array(ObsA));energy.append(np.array(ObsE));area.append(aw);first.append(fw)
        Cenergy.append(ObsC);Cfirst.append(cw)
    record=dict(id=ix,b=names,t=TD,area=np.concatenate(area,axis=1),first=np.concatenate(first,axis=1),
                cfirst=np.concatenate(Cfirst,axis=1),alt=np.concatenate(alt,axis=2),
                energy=np.concatenate(energy,axis=2),cenergy=np.concatenate(Cenergy,axis=2))
    np.savez_compressed(out/'early.npz',**record)
def channels0(y,c):
    q=np.zeros((64,len(y),3));m=np.bincount(c,minlength=64)
    np.add.at(q,c,y.transpose(1,0,2))
    return q.transpose(1,0,2)/np.sqrt(np.maximum(m,1))[None,:,None]
def long():
    ids=[];draw=[];arms=[];v=[];signed=[];names=[];counts=[];grams=[]
    errA=errW=0.
    for job in cases():
        j,d,arm=job
        if d==6:continue
        with np.load(filename(job)) as z:
            G=z["G"]
            a=np.einsum('i,uvtij,j->uvt',SGN/6,G,SGN/6)
            V=np.trace(G,axis1=-2,axis2=-1)/6
            assert np.max(abs(a[:,0]-a[:,1]-a[:,2]))<1.e-8
            assert np.max(abs(V[:,0]-V[:,1]-V[:,2]))<1.e-8
            assert np.all(a>=-1.e-12) and np.all(a<=V+1.e-12)
            # Keep per-orbit energies, not individual trajectories.
            ids.append(j);draw.append(d);arms.append(arm)
            v.append(V);signed.append(a)
            nn=z["names"]; names.append(z['n'])
            q=np.unpackbits(z['Z'],axis=-1,count=len(nn)).astype('int32')
            cells=np.eye(64,dtype=np.int32)[nn]
            Y=q@cells
            assert np.array_equal(Y.sum(2),q.sum(2))
            assert Y.max()<2**15
            counts.append(Y.astype('int16'))
            grams.append((q@q.swapaxes(-1,-2)).astype('int16'))
            if j==1 and d==0:
                with np.load(dest/f'full_{arm}.npz') as zz:
                    U=zz['U']
                    for p,reg in enumerate(['near','far']):
                        mask=zz[reg]
                        name=zz['b'][mask]
                        for t,u in enumerate(U[:,:,mask]):
                            den=channels0(u,name)
                            m=np.bincount(name,minlength=64)
                            res=u-den[:,name]/np.sqrt(m[name])[None,:,None]
                            for l,X in enumerate((u,den,res)):
                                w=sum(((X[r]-X[s])**2).sum() for r,s in combinations(range(6),2))/36
                                a2=(((X[:3].sum(0)-X[3:].sum(0))/6)**2).sum()
                                errA=max(errA,abs(a2-a[p,l,t]))
                                errW=max(errW,abs(w-V[p,l,t]))
    assert max(errA,errW)<1.e-8
    print("Independent position contrasts",errA,errW)
    np.savez_compressed(out/'long.npz',id=ids,draw=draw,arms=arms,t=TL,n=names,a=signed,v=v,
                        far_cells=counts,far_gram=grams,check=[errA,errW])
if __name__=='__main__':
    rows=verify()
    early();long()
    print("Verified",len(rows), "orbits.",flush=True)
