"""Export m, overlap, blinded score tables and norms. Exclude trajectories and individual particles."""
from duo_fetch import check,read,validate_lock,validate,receipt,np,json,Path
from duo_fields import N,NA,NB,key,pair,dots
def layout():
    return [('last',m,u) for m in (1,2,4,8,16,32,64)
            for u in (['none'] if m==1 else ['none','far','near'])]+[('speed',4,'none')]
def check_dense(arr,view,order,rs):
    """Another construction at the registered scale, from a dense indicator and all launch pairs."""
    z=arr['z']
    c=np.ravel_multi_index((arr['xyz']//16).T,(4,4,4))
    w=np.eye(64,dtype=np.int64)
    ranks=arr['rank' if view=='last' else 'speed']
    U,V=[ranks[:,z==s]@w[c[z==s]] for s in (0,1)]
    C,D=[N*X-X.sum(axis=0) for X in (U,V)]
    pm=np.arange(64).reshape((4,)*3)
    for d,offset in dict(none=(0,0,0),far=(2,2,2),near=(1,0,0)).items():
        if d not in rs: continue
        R=np.roll(pm,offset,axis=(0,1,2)).ravel()
        DD=D[:,R]
        X,Y=(np.bincount(c[z==s],minlength=64) for s in (0,1))
        S,a,b,i,j=rs[d]
        check(np.array_equal(S,(C@DD.T)[:,order]))
        check(np.array_equal(a,(C*C).sum(1)) and np.array_equal(b,(DD*DD).sum(1)[order]))
        check(i==np.count_nonzero(X*Y[R]) and j==int(X@Y[R]))
        # Directly expand the pairwise sums using exact integer rescaling.
        X1=U*NB
        Y1=V[:,R]*NA
        full=X1+Y1
        def W(X):
            return sum(int(np.square(X[k+1:]-X[k]).sum(dtype=np.int64))
                       for k in range(N-1))
        # A single W term can exceed int64 on very uneven configurations.
        # At m=4 the coordinate extrema are small. Check the bound first.
        for Z in [X1,Y1,full]:
            check(N*sum(int(x)**2 for x in np.ptp(Z,axis=0))<2**63)
        check(N*W(X1)==sum(int(u) for u in a)*NB**2)
        check(N*W(Y1)==sum(int(u) for u in b)*NA**2)
        check(N*(W(full)-W(X1)-W(Y1))==2*int(S[:,np.argsort(order)].trace())*NA*NB)
def run():
    kept=validate_lock()
    rows=json.loads(receipt.read_text())
    validate(rows,kept)
    cases=layout()
    out=dict(T=[],id=[],order=[],j=[],nt=[],time=[],S=[],a=[],b=[],cells=[],contacts=[])
    for row in rows:
        t,k=row['T'],row['id']
        meta,arr=read(t,k)
        check(row==meta)
        z=arr['z'];x=arr['xyz'];order=key(t,k)
        r={}
        for v,m,d in cases:
            if (v,m) not in r:
                rank=arr['rank' if v=='last' else 'speed']
                A,B=pair(m,x//(64//m),rank,z,order)
                r[v,m]={}
            r[v,m][d]=dots(m,A,B,d)
        for v in ['last','speed']:check_dense(arr,v,order,r[v,4])
        data=[r[v,m][d] for v,m,d in cases]
        for i,keyname in enumerate(['S','a','b','cells','contacts']):out[keyname].append([c[i] for c in data])
        for k2,name in [('T','T'),('id','id'),('j','j'),('nt','nt'),('time','t')]:out[k2].append(row[name])
        out['order'].append(order)
    root=Path('results/duo')
    root.mkdir(exist_ok=True,parents=True)
    p=root/'tables.npz'
    record={k:np.asarray(v) for k,v in out.items()}
    record.update(layout=np.asarray(cases))
    if p.exists():
        with np.load(p,allow_pickle=False) as old:
            for k in record:check(np.array_equal(record[k],old[k]))
    else:np.savez_compressed(p,**record)
    print('Start count, cases, queries, candidates',record['S'].shape,'dense checks passed, bytes',p.stat().st_size)
if __name__=='__main__':run()

