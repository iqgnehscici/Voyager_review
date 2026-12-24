"""T47. Exact parity laws, abstract check and G6 aggregate. Read only G6.
Use from the R2 directory, or via reproduce.py disjoint. No G7 data required.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product,permutations,combinations
from math import comb
from pathlib import Path
import argparse,csv,json
import numpy as np

DEST=Path("results/disjoint")
def write(name,rows):
    with (DEST/name).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]))
        w.writeheader()
        for r in rows:w.writerow(r)
def colored_partitions(n,begin=(0,)):
    if len(begin)==n:
        yield np.array(begin,dtype=np.int64)
    else:
        for j in range(max(begin)+2):yield from colored_partitions(n,begin+(j,))
def local_test():
    out=[]
    for n in range(2,7):
        order=np.array(list(permutations(range(n))),dtype=np.int64)
        z=np.arange(n)
        diff=(order[:,:,None]>order[:,None,:]).astype(int)-(z[:,None]>z[None,:])
        stats=Counter(); mins=[10**6]*5
        for colors in colored_partitions(n):
            stats["colorings"]+=1
            d=diff*(colors[:,None]!=colors[None,:])
            k=np.abs(d).sum(axis=(1,2))//2
            v=(d.sum(2)**2).sum(1)
            one=np.eye(max(colors)+1,dtype=int)[colors]
            h=((d@one)**2).sum((1,2))
            diag=2*k
            q=v+h-diag
            i,j=np.nonzero(np.triu(colors[:,None]!=colors[None,:],1))
            t=d[:,i,j];u=one[i]-one[j]
            E=np.column_stack([i,j])
            overlap=(E[:,None,:,None]==E[None,:,None,:]).any(axis=(2,3))
            gram=u@u.T
            direct=(t@(gram*overlap)*t).sum(1)
            rhs=(t@(gram*(~overlap))*t).sum(1)
            W=((t@u)**2).sum(1)
            assert (direct==q).all() and (W==q+rhs).all()
            assert (v>=k).all() and (h>=k).all()
            a,b=sorted(list(map(int,np.bincount(colors)))+[0])[-2:]
            assert np.all(q<=(n+a+b-2)*k)
            valid=k>0
            for f,array in enumerate([v-k,h-k,q,(n+a+b-2)*k-q,rhs]):
                if valid.any(): mins[f]=min(mins[f],int(array[valid].min()))
            stats['trials']+=len(k)
            stats['nontrivial']+=int(valid.sum())
            stats['zero_Q_nontrivial']+=int(((q==0)&valid).sum())
            stats['negative_R']+=int((rhs<0).sum())
            stats['equal_upper']+=int(((q==(n+a+b-2)*k)&valid).sum())
        out.append(dict(n=n,**{s:stats[s] for s in ('colorings','trials','nontrivial','zero_Q_nontrivial','negative_R','equal_upper')},
            v_margin=mins[0],h_margin=mins[1],Q_min=mins[2],upper_margin=mins[3],R_min=mins[4]))
    return out
def parity(r):
    scores=[]; signs=[]
    n=8*r
    for x,y,z,w in product([-1,1],repeat=4):
        signs.append(x*y*z*w)
        a=[]
        for j,(s,t) in enumerate(((x,y),(-x,-y),(z,w),(-z,-w))):
            for b in (2+s,3+t): a.extend((10*j+b)*n+i for i in range(r))
        assert len(set(a))==n;scores.append(a)
    S=np.array(scores,dtype=np.int64)
    ranks=S.argsort(1).argsort(1)+1
    first=np.array(signs)==1
    def compare(t):
        assert Counter(t[first].tolist())==Counter(t[~first].tolist())
    for i in range(n):
        compare(ranks[:,i])
    counted=0
    if r<=4:
        for a,b,c in combinations(range(n),3):
            compare((S[:,a]*100000+S[:,b])*100000+S[:,c]); counted+=1
    res=[]
    for code,g in [('coarse',(np.arange(n)//r)%2),('fine',(np.arange(n)//r)%2+2*(np.arange(n)//(4*r)))]:
        assert all(h==n//(max(g)+1) for h in np.bincount(g))
        total=ranks@np.eye(max(g)+1,dtype=np.int64)[g]
        i,j=np.nonzero(np.triu(g[:,None]!=g[None,:],1))
        values=(ranks[:,i]>ranks[:,j]).astype(np.int64)
        for p in sorted({F(0),F(1),F(1,2),min(F(1),F(3,r))}):
            weights=np.where(first,p.numerator,p.denominator-p.numerator)
            den=int(weights.sum());assert den==8*p.denominator
            s=weights@total
            var=F(int((weights@(total**2)*den-s**2).sum()),(n*den)**2)
            pos=weights@values
            D=F(int(2*(pos*(den-pos)).sum()),n*den**2)
            W=2*var;Xi=W/D
            assert D==F(3*r,16)
            assert Xi==(F(r,3)*p if code=='coarse' else F(r,6))
            res.append(dict(r=r,code=code,sites=n,compared_triples=counted,
                compared_ranks=n,p=str(p),W=str(W),D=str(D),Xi=str(Xi)))
    return res
def inversions_all_pairs(order,labels):
    # Per-edge total of disagreement over all launch pairs with direct label counts.
    m,n=order.shape;k=0
    for i in range(n-1):
        left=order[:,i:i+1]; p=(left>order[:,i+1:]).sum(axis=0)
        k+=int((p*(m-p))[labels[i]!=labels[i+1:]].sum())
    return k
def star_weight(h,lam):
    others=sorted(int(y) for y in h if y)[1:]
    n=sum(map(int,h))
    def upper(x):
        return n*x>max(others) and sum(F(p,1)/(n*x-p) for p in others)<=1
    assert upper(lam) and not upper(lam-F(1,10**6))
def vsum(values):
    a=np.array(values,dtype=np.int64)
    if int(np.max(np.abs(a)))**2*len(a)*a.size>=2**63:
        a=a.astype(object)
    value=int(len(a)*(a*a).sum()-(a.sum(0)**2).sum())
    assert value>=0;return value
def species_record(order,c,lam):
    m,n=order.shape;L=64
    h=np.bincount(c,minlength=L)
    a,b=sorted(map(int,h))[-2:]
    star_weight(h,lam)
    K=inversions_all_pairs(order,c)
    Y=np.zeros((m,L),dtype=np.int64)
    s=np.empty((m,n,L),dtype=np.int16)
    eyes=np.eye(L,dtype=np.int16)
    for idx,row in enumerate(order):
        t=row.argsort()
        assert np.all(np.diff(row[t])==1)
        s[idx,t]=np.cumsum(eyes[c[t]],axis=0,dtype=np.int16)
        s[idx,np.arange(n),c]=0
        Y[idx]=np.bincount(c,weights=s[idx].sum(axis=1),minlength=L).astype(np.int64)
    A=vsum(s.sum(2));B=vsum(s)
    assert K<=A<=n*K and K<=B<=(a+b)*K
    Q=F(A+B-2*K,n*n)
    D=F(K,n)*lam;bound=F(n+a+b-2,n)/lam
    assert 0<=Q<=D*bound
    return Q,D,bound,Y,n,K,A,B
def glass():
    with open('results/crosspairs/decomposition.csv') as f:geom=list(csv.DictReader(f))
    with open('results/crosspairs/paired.csv') as f:panel=list(csv.DictReader(f))
    with open('results/crosspairs/decision.json') as f:dec=json.load(f,parse_float=F)
    allrows=[];parts=[];summary=[]
    for t in ('04685','056'):
        records=[]
        with np.load('results/ranks/T'+t+'.npz',allow_pickle=False) as z:
            for sid,c,s,h in zip(z['id'],z['cells8'].astype(int),z['species'],z['rank']):
                C=c//128*16+((c//16)%4)*4+(c%8)//2
                m=len(h);ji=comb(m,2);Q=D=b=F(0)
                cross=[]
                keep=lambda row:row['T']==t and int(row['id'])==sid and row['mode']=='main' and row['d']=='4'
                joint,=filter(keep,panel)
                for a in (0,1):
                    rr,=(v for v in geom if keep(v) and int(v['species'])==a)
                    Qs,Ds,bs,Y,n,K,A,B=species_record(h[:,s==a],C[s==a],F(rr["lambda_up"]))
                    assert abs(float(rr['K'])-K/ji)<1.e-7
                    Q+=Qs;D+=Ds;b=max(b,bs);cross.append((Y,n))
                    parts.append(dict(T=t,id=sid,species=a,sites=n,pairs=ji,K=K,A=A,B=B,
                        W_num=vsum(Y),bound=str(bs),Q=str(Qs/ji),D=str(Ds/ji)))
                (y0,n0),(y1,n1)=cross
                y=n1*y0+n0*y1
                # Center first. vsum switches to Python integers if an int64 bound is unsafe.
                y=y-y[0:1]
                W=F(vsum(y),(n0*n1)**2)
                assert abs(float(W/ji)-float(joint['W']))<1.e-8 and abs(float(D/ji)-float(joint['D']))<1.e-8
                S=sum(F(vsum(y),n*n) for y,n in cross)
                allrows.append(dict(T=t,id=sid,W=float(W/ji),D=float(D/ji),Q=float(Q/ji),
                    within_disjoint=float((S-Q)/ji),between_species=float((W-S)/ji),net4=float((W-Q)/W),bound=float(b)))
                records.append((W/ji,D/ji,Q/ji,S/ji,b))
        W,D,Q,S=(sum(r[i] for r in records) for i in range(4))
        b=max(r[-1] for r in records)
        summary.append(dict(T=t,number=len(records),Xi=float(W/D),Q_D=float(Q/D),D4_D=float((W-Q)/D),
            identical_or_touching=float(Q/W),same_species_disjoint=float((S-Q)/W),
            between_species=float((W-S)/W),disjoint=float((W-Q)/W),b=str(b),b_up=float(b),
            confidence_lower={k:float(1-b/r['lo']) for k,r in dec["inversion"].items()} if t=='04685' else {}))
    write("species.csv",parts);write("panel.csv",allrows)
    return summary
def main():
    DEST.mkdir(exist_ok=True,parents=True)
    out=local_test()
    write('small.csv',out)
    print(out[-1],flush=True)
    cases=[row for r in (1,2,3,4,8,16,32) for row in parity(r)]
    write('parity.csv',cases)
    print(len(cases),'parity rows',flush=True)
    if '--test' not in __import__('sys').argv:
        final=glass()
        print(json.dumps(final,indent=2))
        (DEST/'summary.json').write_text(json.dumps(final,indent=2)+'\n')
if __name__=='__main__':main()

