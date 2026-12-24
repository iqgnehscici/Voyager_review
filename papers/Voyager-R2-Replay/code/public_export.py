"""G8 pair statistics. No network requests. Compute W, Q and eligible crossings.
Definitions fixed at T47. Pilot can be exported before G8 is locked.
"""
import argparse
import csv,hashlib,json
import numpy as np
from pathlib import Path
import rank_cross as cr
from rank_cross import g
from step_export import grouped
from public_ranks import groups,root,sha
from fractions import Fraction as F

def distances(a):
    x=a.astype(np.float64).reshape(len(a),-1)
    assert int(np.max(np.abs(a)))**2*x.shape[1]<2**52
    gram=x@x.T
    assert np.array_equal(gram,np.rint(gram))
    h=gram.astype(np.int64)
    i,j=np.triu_indices(len(x),1)
    result=h[i,i]+h[j,j]-2*h[i,j]
    assert np.min(result)>=0
    return result
def details(z,rank,grid,check_all=False):
    grid=np.asarray(grid,dtype=np.int64)
    d=64;l=len(rank)
    W,K=grouped(z,rank,grid)
    A=[];B=[];Y=[];checks=0
    cts=np.array([np.bincount(grid[z==a],minlength=d) for a in (0,1)])
    stars=np.array([cr.star(r) for r in cts])
    assert np.all(cts.sum(axis=1)==g.NS) and np.min(stars)>0
    for a in (0,1):
        c=grid[z==a];r=rank[:,z==a];n=len(c)
        s=np.empty((l,n,d),dtype=np.int16)
        eyes=np.eye(d,dtype=np.int16)
        for idx,row in enumerate(r):
            t=row.argsort()
            assert np.array_equal(row[t],np.arange(n)+1)
            s[idx,t]=np.cumsum(eyes[c[t]],axis=0,dtype=np.int16)
            s[idx,np.arange(n),c]=0
        v=s.sum(2,dtype=np.int64)
        A.append(distances(v))
        B.append(distances(s))
        Y.append(v@eyes[c].astype(np.int64))
        assert np.all((K[a]<=A[-1])&(A[-1]<=n*K[a].astype('int64')))
        top=sum(sorted(map(int,cts[a]))[-2:])
        assert np.all((K[a]<=B[-1])&(B[-1]<=top*K[a].astype('int64')))
        # Direct, independently indexed inversion table on the first pair, blocked by rows.
        if check_all:
            count=va=vb=0
            for cut in range(0,n,96):
                left=slice(cut,min(cut+96,n))
                mask=(c[left,None]!=c[None,:])
                L=(r[0,left,None]>r[0,None,:]).astype(np.int64)-(r[1,left,None]>r[1,None,:])
                L*=mask
                count+=int(np.abs(L).sum());va+=int((L.sum(1)**2).sum())
                for row in L:vb+=int((np.bincount(c,weights=row)**2).sum())
            assert 2*K[a,0]==count and A[-1][0]==va and B[-1][0]==vb
            checks+=1
    i,j=np.triu_indices(l,1)
    yy=sum(y*(g.C//n) for y,n in zip(Y,g.NS))
    assert np.all(W.astype(object)==np.sum((yy[i]-yy[j]).astype(object)**2,axis=1))
    return W,K,np.array(A),np.array(B),cts,stars,checks
def run(arm):
    tasks=groups(arm)
    receipt=json.loads(Path(f'checks/{arm}_receipt.json').read_text())
    assert len(receipt)==len(tasks)
    d=Path('results/'+arm);d.mkdir(exist_ok=True)
    for t in ('044','056'):
        ids=[];outputs=[];st=[];q=0
        for (u,k),r in zip(tasks,receipt):
            assert (r['T'],r['id'])==(u,k)
            if u!=t:continue
            with np.load(root/f'T{u}_{k}.npz',allow_pickle=False) as f:
                assert r==json.loads(str(f['meta'])) and r['sha_rank']==sha(f['rank'])
                out=details(f['species'],f['rank'],f['cells'],True)
            q+=out[-1]
            st.append((r['j'],r['nt'],r['t']));ids.append(k);outputs.append(out[:-1])
            print('verified',t,k,len(outputs),flush=True)
        W,K,A,B,h,l=map(np.array,zip(*outputs))
        np.savez_compressed(d/f'T{t}.npz',id=ids,W=W,K=K,A=A,B=B,h=h,l=l,times=st)
        print(t,'direct integer checks (one pair per species and start)',q,flush=True)
if __name__=='__main__':
    import sys
    run(sys.argv[1])

