"""Fixed-geometry kinetic allowance and an exact null for projected ballistic motion."""
from audit import *
from measure import scorevec,grouped,summarize
from pilot import aggregate
def kinetic(z,c):
    geo=k.geometry(z,c);n=len(z)
    assert n>=6
    def K(m):return 1+max(1/(m-1),(5*m-3)/(3*(m-1)**2))
    A=K(n)/(1-1/(n-1))
    _,ids=np.unique(c,return_inverse=True)
    q=sum(np.bincount(ids[z==a],minlength=ids.max()+1)/np.sum(z==a)/lam for a,lam in geo['lam'].items())
    Q=2*K(n-1)*max(q)
    return dict(kinetic=A+Q,K_A=A,K_Q=Q,a1=geo['a1'],lambda_max=max(geo['lam'].values()),M=geo['M'])
def ka():
    from decimal import Decimal,ROUND_CEILING
    ids=json.loads(Path('data/replay/audit/rank_outputs.json').read_text())
    lst=sorted(set((r['state'],int(r['id']))for r in ids))
    rows=[]
    for t,i in lst:
        with np.load(f'data/G6/T{t}_{i}.npz') as f:x,z,L=f['x'],f['types'],float(f['box'][0])
        for b in [2,4,8]:
            c=k.cells_at(x,L,b)
            r=kinetic(z,c)
            rows.append(dict(T=t,id=i,side=b,**r))
    csvout('results/g6-kinetic.csv',rows)
    for t in ['04685','056']:
        for b in [2,4,8]:
            print(t,b,'A+Q,max lambda,max M',*[Decimal(str(max(r[g] for r in rows if r['T']==t and r['side']==b))).quantize(Decimal('.000001'),ROUND_CEILING) for g in ('kinetic','lambda_max','M')])
def hs(eta,role,first,end):
    rows=[];balls=[]
    for i in range(first,end):
        d,x,z,L=setup(eta,role,i)
        c=k.cells_at(x,L,3)
        r=kinetic(z,c)
        rows.append(dict(eta=eta,role=role,id=i,**r))
        assert r['kinetic']<r['a1']
        # Entirely new simulation keys, separate from EDMD releases.
        w=rng('kinematic',eta,role,i).standard_normal((24,len(x),3))
        v=w-w.mean(1,keepdims=True);v/=np.sqrt(np.mean(v*v,axis=(1,2),keepdims=True))
        assert np.max(abs(v.mean(1)))<1.e-12
        s,pack,y=grouped(x,v,L,c)
        p,_,q=grouped(x,w,L,c)
        assert np.array_equal(p['W'],s['W']) and np.array_equal(p['D'],s['D'])
        for view,stat in [('raw',scorevec(v,z,c)),('group',s)]:
            balls.append(dict(id=i,view=view,**summarize(stat)[0]))
    out=Path('results',f'HS{round(100*eta)}','quality')
    csvout(out/f'{role}-kinetic.csv',rows)
    csvout(out/f'{role}-ballistic.csv',balls)
    print(eta,role,'kinetic upper',max(a['kinetic'] for a in rows),'min a1',min(a['a1'] for a in rows),'Xi',*[aggregate([q for q in balls if q['view']==v])['Xi']for v in ('raw','group')])
if __name__=='__main__':
    if sys.argv[1]=='G6':ka()
    else:hs(float(sys.argv[1]),sys.argv[2],int(sys.argv[3]),int(sys.argv[4]))
