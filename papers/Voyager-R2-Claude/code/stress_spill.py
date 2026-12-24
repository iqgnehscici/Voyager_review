"""T45 post hoc. Exact expectation of the W offsets and a direct accounting on saved tables."""
from stress_design import masks, ROOT, OUT
from stress_score import predict,reconstruct
from fractions import Fraction as F
import hashlib
import json
import numpy as np

def check():
    l=576
    x=1/l
    w=masks(l)
    pop=np.bincount(w[2])
    n0,n1,n2,n3=map(int,pop)
    # The second symbol of the aggregate table is the original color, not a direction.
    b=(w[2]==2).astype(float).reshape(l,l)
    t=2*np.pi*np.fft.fftfreq(l)
    lam=2*x/3*(3-np.cos(t)[:,None]-np.cos(t)[None,:]-np.cos(t[:,None]-t[None,:]))
    spill=(abs(np.fft.fft2(b))**2*(-np.expm1(-lam))).sum()/b.size
    assert abs(spill-np.sum(b*np.fft.ifft2(-np.expm1(-lam)*np.fft.fft2(b)).real))<1e-7
    prop=spill/(3*n2)
    rpop=np.bincount(w[1])
    off=F(int(rpop[0]-rpop[3]),4*100*l)
    assert 0<off<1
    data=ROOT/'build/stress_paths.bin'
    assert hashlib.sha256(data.read_bytes()).hexdigest()==json.loads((OUT/'decision.json').read_text())['sha256']
    delta=np.fromfile(data,dtype='<i4').reshape(40,4096,3,4,4)[33,:,2]
    full=delta+np.diag(pop)[None]
    assert np.all(full>=0) and np.all(delta.sum(1)==0)
    hat=delta[:,2,[0,1,3]].sum(axis=1)/(3*n2)
    H=delta[:,0,1]+delta[:,3,1]-delta[:,1,0]-delta[:,1,3]
    diff=-(n0+n3-2*n1)
    est=H+diff*hat
    k,d,c=reconstruct(full,pop,0,0,True)
    assert np.array_equal(hat,c)
    pred,_,v=predict(k,48,4*hat/x,True)
    assert np.max(abs(v['J']-est))<1e-10
    # Redo the two largest gates without relying on the convention for the other ones.
    wd=np.abs(v['T'])>3+2*np.sqrt(4*hat/x*48)
    quiet=np.abs(est)<=.16*np.sqrt(48)
    sizebad=(v['D']<48)|(v['D']>480)
    assert np.array_equal(wd|quiet|sizebad,pred=='S')
    def avg(o):return float(np.mean(o))
    res={'W_pop':pop.tolist(),'R_pop':rpop.tolist(),'R_subtract_at_.01x':str(off),
         'spill_expected':float(spill),'spill_mean':avg(3*n2*hat),
         'reset_proxy_expected':float(4*prop/x),'reset_proxy_mean':avg(4*hat/x),
         'shift_multiplier':diff,'H_bias':float(diff*prop),
         'H_known_mean':avg(H),'H_blind_mean':avg(est),
         'quiet':avg(quiet),'wide':avg(wd),'both':avg(wd&quiet),'bad_size':avg(sizebad),
         'recall':avg(pred=='S'),'paths':len(pred)}
    print(res)
    (OUT/'spill.json').write_text(json.dumps(res,indent=2)+'\n')

if __name__=='__main__':
    check()
