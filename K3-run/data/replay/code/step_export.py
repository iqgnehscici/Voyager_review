"""Verify all G7 jobs and save only derived pairs and diagnostics.
No use of a single outcome before the full 384-job seal and pre-opening checks."""
from pathlib import Path
import csv,hashlib,json,sys
import numpy as np
import rank_cross as cr
from rank_cross import g
H=cr.H
out=Path('results/step')
NS=g.NS
def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def verify():
    from step_run import jobs,launch
    old={r['vh'] for r in json.loads(Path("audit/rank_outputs.json").read_text())}
    for manifest in ['audit/step_pre.sha256','audit/step_scoring_pre.sha256']:
        for x in Path(manifest).read_text().splitlines():
            h,p=x.split(maxsplit=1)
            assert sha(p)==h,p
    rows=json.loads(Path("audit/step_outputs.json").read_text())
    assert len(rows)==len(jobs())==384 and len({r["vh"] for r in rows}-old)==384
    assert max(max(r['com']) for r in rows)<1.e-6 and max(max(r['drift']) for r in rows)<.002
    for j,r in zip(jobs(),rows,strict=True):
        assert launch(j,True)==r,j
    print('All G7 seeds, step pairs, stability, checksums and rank permutations verified',flush=True)
def table(p,rows):
    with p.open('w') as f:
        obj=csv.DictWriter(f,dict.fromkeys(k for r in rows for k in r),lineterminator='\n')
        obj.writeheader();obj.writerows(rows)
def grouped(z,rank,grid):
    """Store W numerator / C² and unweighted integer inversion counts / pair.
    The subsequent exact tests use the rounded-up star constants in units of 1e-6."""
    i,j=np.triu_indices(len(rank),1)
    z=np.asarray(z)
    X,unit=g.score_vectors(z,rank,None,'smooth')
    Y=np.array([np.bincount(grid,weights=x,minlength=64) for x in X],dtype=np.int64)
    W=np.sum((Y[i]-Y[j]).astype(object)**2,axis=1)
    assert max(W)<2**64
    K=[cr.dis(rank[:,z==a])-cr.dis(rank[:,z==a],grid[z==a]) for a in range(2)]
    assert min(min(k) for k in K)>=0
    return W.astype(np.uint64),np.array(K,np.int32)
def diag(z,rank,grid,rel):
    return [g.pair(*[v,grid,4,unit])[2] for k in g.KINDS
            for v,unit in [g.score_vectors(z,rank,rel,k)]]
def reduce_data():
    from step_run import where,steps,nend,ids,states,seed,ranks
    out.mkdir(parents=True,exist_ok=True)
    starts=[];sweep=[];legacy=[];facts=[]
    for t in states:
        R=[];M=[];C=[];F=[]
        for k in ids:
            x,v,z,L=seed((t,k,0))
            cells=np.ravel_multi_index(np.floor(8*(x%L)/L).astype(int).T,(8,8,8))
            grid=g.grid(cells,4)
            ct=np.array([np.bincount(grid[z==a],minlength=64) for a in (0,1)])
            star=[cr.star(y) for y in ct];C.append(ct);F.append(star)
            assert np.array_equal(ct.sum(axis=1),NS)
            rank=[];rel=[];path=[];overlap=[];msd=[];base=[]
            for b in range(12):
                job=t,k,b
                base.append(ranks(seed(job)[1],z))
                with np.load(where(job),allow_pickle=False) as f:
                    rank.append(f['rank']);rel.append(f['relative']<=np.array(g.MS)[z])
                    path.append(f['path']);msd.append(f['msd']);overlap.append(f['overlap'])
            rank=np.asarray(rank);rel=np.asarray(rel)
            # 1 speed panel and 26 (step,lag) panels, indexed in that order.
            rankbank=[np.stack(base)]+[rank[:,a,j] for a in range(2) for j in range(len(steps))]
            W=[];K=[]
            for l,h in enumerate(rankbank):
                w,hk=grouped(z,h,grid)
                W.append(w);K.append(hk)
                # Every structure, lag and step. Same pair as used by direct() in G6B.
                for a in (0,1):
                    assert cr.direct(h[:2,z==a],grid[z==a])==hk[a,0]
                # Full comparison with prior weighted-Hodge implementation at both inherited lags.
                if l==0 or steps[(l-1)%len(steps)] in (550,24400):
                    tot=[cr.dis(h[:,z==a]) for a in range(2)]
                    data,row,pieces=cr.one(t,k,z,h,cells,4,tot,'G7')
                    i,j=np.triu_indices(12,1)
                    assert np.array_equal(data[0][i,j],np.minimum(w.astype(object),6*g.K*g.C*g.C)*H)
                    raw=sum(hk[a].astype(object)*int(star[a]*g.C*(g.C//NS[a])) for a in range(2))
                    assert np.array_equal(data[1][i,j],raw)
                    for piece in pieces:facts.append(dict(index=l,**piece))
            R.append(W);M.append(K)
            starts.append(dict(T=t,id=k,lam0=star[0],lam1=star[1]))
            for a in range(2):
                for j,u in enumerate(steps):
                    vals=dict(T=t,id=k,arm=a,step=u,time=u*.003,
                        path=np.mean(np.array(path)[:,j]),msd=np.mean(np.array(msd)[:,a,j]),
                        overlap=np.mean(np.array(overlap)[:,a,j]))
                    sweep.append(vals)
                    if u==nend[t]:
                        for kind,stats in zip(g.KINDS,diag(z,rank[:,a,j],grid,rel[:,a]),strict=True):
                            legacy.append(dict(T=t,id=k,arm=a,kind=kind,**stats))
            print('Verified paired panel',t,k,flush=True)
        np.savez_compressed(out/f"T{t}.npz",id=ids,steps=steps,counts=C,stars=F,W=R,K=M)
    table(out/'panel.csv',sweep);table(out/'lambda.csv',starts)
    table(out/'inherited.csv',legacy);table(out/'geometry.csv',facts)
def test():
    R=np.random.default_rng(621424)
    z=(np.arange(sum(NS))>=NS[0]).astype(np.uint8)
    for u in range(3):
        assert int(z.sum())==819
        grid=R.integers(0,64,len(z))
        h=np.hstack([np.stack([R.permutation(n)+1 for _ in range(12)]) for n in NS])
        w,K=grouped(z,h,grid)
        i,j=np.triu_indices(12,1)
        X=g.score_vectors(z,h,None,'smooth')[0]
        U,S,row=g.pair(X,grid,4,g.C)
        assert np.array_equal(U[i,j],np.minimum(w,6*g.K*g.C*g.C))
        for a in (0,1):assert K[a,0]==cr.direct(h[:2,z==a],grid[z==a])
        rel=h<=np.array(g.MS)[z]
        assert diag(z,h,grid,rel)[0]==diag(z,h,grid,rel)[2]
    print('G7 synthetic panel reduction OK')
if __name__=='__main__':
    if '--test' in sys.argv:test()
    else:verify();reduce_data()

