"""Independent aggregate checks on public reductions. Requires local T49 rank data."""
from pathlib import Path
from fractions import Fraction as F
from disjoint import species_record,vsum
import csv,json,numpy as np
def check(arm):
    d=Path("results")/arm
    with (d/"starts.csv").open() as f:
        rows={(s['T'],int(s['id'])):s for s in csv.DictReader(f)}
    records=[]
    for t in ('044','056'):
        with np.load(d/f'T{t}.npz',allow_pickle=False) as f:
            ids,L,A,B,K,W=[f[x] for x in ('id','l','A','B','K','W')]
        for i,idx in enumerate(ids):
            with np.load(f'data/public_ranks/T{t}_{idx}.npz',allow_pickle=False) as f:
                names,c,r=[f[x] for x in ('species','cells','rank')]
            parts=[]
            Qsum=Dsum=F(0)
            for a in (0,1):
                same=names==a
                Q,D,b,Y,n,k,h,l=species_record(r[:,same],c[same],F(int(L[i,a]),10**6))
                assert k==int(K[i,a].sum()) and h==int(A[i,a].sum()) and l==int(B[i,a].sum())
                Qsum+=Q; Dsum+=D
                parts.append((Y,n))
            (y0,n0),(y1,n1)=parts
            v=n1*y0+n0*y1
            w=vsum(v-v[:1])
            assert w==sum(map(int,W[i]))
            expected=F(w,(n0*n1)**2)
            s=rows[t,int(idx)]
            for key,z in [('W',expected),('D',Dsum),('Q',Qsum)]:
                assert abs(float(z/435)-float(s[key]))<1.e-9
            a=sum(F(vsum(x),n*n) for x,n in parts)
            records.append(dict(T=t,id=int(idx),W=str(expected),D=str(Dsum),Q=str(Qsum),
                cross=str(expected-a),same=str(a-Qsum)))
            print(t,int(idx),'OK',flush=True)
    (Path('audit')/(arm+'_independent.json')).write_text(json.dumps(records,indent=2)+'\n')
if __name__=='__main__':
    import sys
    check(sys.argv[1])

