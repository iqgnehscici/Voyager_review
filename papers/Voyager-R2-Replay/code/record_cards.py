"""Compact analysis records from fresh G2/G4 simulations only.
Run with --export to rebuild from the full calculation, or without arguments
for the portable local replay with NumPy. No public trajectory is repackaged.
"""
import numpy as np
from pathlib import Path
import json,csv,sys,math
from regional_returns import pair_inputs,invert,BETS
out=Path('results/replay')
out.mkdir(exist_ok=True,parents=True)
def export(g):
    from glass_md import start,path
    from glass_inputs import cases
    from g4_fetch import g4ids
    from g4_run import target
    ids=cases('050',2) if g==2 else g4ids
    h=[];cells=[];length=[]
    for k in ids:
        x,_,L,_=start('050',k)
        length.append(L)
        cells.append([np.ravel_multi_index(np.floor((x%L)*d/L).astype(int).T,(d,d,d)) for d in (2,4,8)])
        y=[]
        for b in range(24):
            p=path(('050',k,b,1)) if g==2 else target(k,b)
            with np.load(p,allow_pickle=False) as a:
                if g==2:assert a['step'][-1]==3600
                dx=(a['X'][-1] if g==2 else a['raw'])-x
            dx-=L*np.rint(dx/L)
            y.append((dx**2).sum(1)<=.30**2)
        h.append(y)
    np.savez_compressed(out/f'G{g}_binary.npz',id=ids,h=np.asarray(h,bool),
                        cells=np.asarray(cells,np.int16),L=np.asarray(length))
def check(g):
    with np.load(out/f'G{g}_binary.npz') as f:
        h=f['h'];b=f['cells'];ids=f['id']
    stat,means=pair_inputs(h,b,ids)
    with np.load(f'results/depth/G{g}_stat.npz') as f:
        assert np.array_equal(stat,f['obs'][:,0])
    assert h.shape==(16,24,4096)
    tab=[];pt=[]
    for j in range(16):
        X=h[j].astype(int)
        a,c=np.triu_indices(len(X),1)
        S=(X[a]!=X[c]).sum(1)
        I=S.mean()/2
        for l,d in enumerate((2,4,8)):
            F=b[j,l]
            sizes=np.bincount(F,minlength=d**3)
            Y=np.array([np.bincount(F[x.astype(bool)],minlength=d**3) for x in X])
            delta=Y[a]-Y[c]
            pos=np.maximum(delta,0)**2;neg=np.minimum(delta,0)**2
            D=np.minimum(pos.sum(-1),neg.sum(-1))
            W=Y.var(0,ddof=1).sum()
            sign=np.abs((abs(delta)*delta).sum(1)).mean()
            assert np.isclose(D.mean(),W-sign/2)
            pt.append(dict(g=g,id=ids[j],d=d,W=W,I=I,D=D.mean(),S=S.mean(),sign=sign,
                  Q=X.mean(),chi=X.sum(1).var(ddof=1)/4096))
            # ID 1 or 13 and launch indices 0,1 by construction. Never select
            # the pair by contrast, even if a scale gives zero.
            if j==0:
                z=delta[0]
                for ii in range(d**3):
                    r,t,u=np.unravel_index(ii,(d,d,d))
                    tab.append(dict(g=g,id=ids[j],d=d,x=r,y=t,z=u,n=sizes[ii],Y0=Y[0,ii],Y1=Y[1,ii],
                                    xdiff=z[ii],plus2=pos[0,ii],minus2=neg[0,ii]))
                print(g,ids[j],d,'total',list(map(int,Y[:2].sum(1))),'S',S[0],
                      'pos2',pos[0].sum(),'neg2',neg[0].sum(),'D',D[0])
                if d==2:print('Y at d=2',Y[:2].tolist())
    print(g,means,invert(stat))
    for v,scale in zip(means,[2,4,8]):
        z=[r for r in pt if r['d']==scale]
        assert abs(v-sum(u['D'] for u in z)/sum(u['S'] for u in z))<1.e-13
    return tab,pt
def write(p,rows):
    with (out/p).open('w',newline='') as f:
        z=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        z.writeheader();z.writerows(rows)
if __name__=='__main__':
    table=[];points=[]
    for g in (2,4):
        if '--export' in sys.argv:export(g)
        t,p=check(g);table+=t;points+=p
    write('first_pair.csv',table);write('scales.csv',points)

