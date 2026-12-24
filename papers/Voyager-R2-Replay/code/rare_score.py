"""T44 per-plate finite tests. Only K is used for its own classifier."""
from rare_design import *
from scipy.special import i0e
from scipy.stats import beta
from palette_score import general,metric,MERGE
from math import sqrt
import hashlib
def decision(z,c,g,d):
    m=d['m'];q=d['q'];h=d['h']
    D,j,a,r=metric(MERGE.T@z@MERGE)
    if c=='G':
        y,o=general(d,z)
        p=o['sq_j']<=sqrt(q);b=o['sq_a']<=2*sqrt(q)
        y0=np.where(p&~b,'U',np.where(b&~p,'D','B'))
        assert np.array_equal(y,np.where(o['first_stage'],'S',y0))
        return y,y0,o['first_stage'],o['sq_j'],o['sq_a'],o
    b=np.array([g['b'+str(i)] for i in range(3)],np.int64)
    v=((r-D[:,None]*(1-3*b/b.sum()))**2).sum(1)/3
    outside=(D<m)|(D>10*m);sj=j<=.015*h**.25*D;lv=v>.8*h**.75*D
    bad=outside|sj|lv
    X=z[:,0,3]-z[:,3,0]
    Y=z[:,0,3]+z[:,3,0]-z[:,1,3]-z[:,3,1]
    y=np.where((X==0)&(Y!=0),'U',np.where((Y==0)&(X!=0),'D','B'))
    return np.where(bad,'S',y),y,bad,X,Y,dict(outside=outside,small_J=sj,large_V=lv)
def interval(k,n,al=.025):
    return (float(beta.ppf(al,k,n-k+1)) if k else 0.,
            float(beta.ppf(1-al,k+1,n-k)) if k<n else 1.)
def contrast(d,name,y,v,law):
    a=y==law;b=v==law
    t=a.astype(float)-b
    return dict(**d,comparison=name,left=int(a.sum()),right=int(b.sum()),
         only_left=int((a&~b).sum()),only_right=int((b&~a).sum()),
         changed=int((y!=v).sum()),delta=float(t.mean()),se=float(t.std(ddof=1)/sqrt(len(t))))
def test(d,label,k,limit):
    n=d['N']
    lo=interval(k,n,.05/12)[0]
    return dict(**d,test=label,hits=k,proportion=k/n,lower=lo,threshold=limit,passed=lo>limit)
def main():
    for ln in (ROOT/'audit/rare_pre.sha256').read_text().splitlines():
        s,p=ln.split(maxsplit=1)
        assert s==hashlib.sha256((ROOT/p).read_bytes()).hexdigest()
    p=ROOT/'build'/'rare_paths.bin'
    z=np.fromfile(p,dtype='<i4').reshape(-1,9,4,4)
    assert z.shape==(40*4096,9,4,4)
    assert not z.sum(axis=-1).any() and not z.sum(axis=-2).any()
    geo={(r['q'],r['kappa'],r['code']):r for r in check()}
    A=[];B=[];C=[];P=[]
    for d,Z in zip(cases(),z.reshape(40,4096,9,4,4),strict=True):
        Z=Z.astype(np.int64)
        q=d['q'];k=d['kappa'];n=d['N'];t=d['law'];law='S' if t=='H' else t
        turnlaw=law!='S'
        full={}
        for u,c in enumerate('GRPC'):
            g=geo[q,k,c]
            z0=g['H0']
            if c in 'RP' and turnlaw:
                b=i0e(2*z0/3)
                calc=1-(2*b*(1-b) if law=='B' else i0e(4*z0/3))
                bound=min(1.,24*z0*d['x'])
            else:calc=bound=None
            both=[]
            for col,a in zip((u,u+4,8) if c=='G' and turnlaw else (u,u+4),["permutation","additive","interior"]):
                y,l,fail,X,Y,m=decision(Z[:,col],c,g,d)
                h={**d,'code':c,'experiment':a}
                good=y==law
                for label,y0 in [('full',y),('local',l)]:
                    if label=='local' and not turnlaw:continue
                    hits=int((y0==law).sum())
                    low,high=interval(hits,n)
                    A.append(dict(**h,reading=label,hits=hits,acc=hits/n,lower=low,upper=high,
                        clean=calc if label=='local' else None,**{'n'+b:int((y0==b).sum()) for b in 'UDBS'},
                        gate_reject=int(fail.sum()),gate_out=int(m['outside'].sum()),
                        gate_J=int(m['small_J'].sum()),gate_V=int(m['large_V'].sum())))
                if a=="permutation" and c=='R' and q==8:
                    P.append(test(d,"R full correct",int(good.sum()),.7 if turnlaw else .8))
                both.append((y,l,X,Y))
            full[c]=both
            (y,l,X,Y),(w,r,Q,V)=both[:2]
            B.append(contrast(d,c+" additive minus dynamics",w,y,law))
            if turnlaw:
                B.append(contrast(d,c+" additive minus dynamics local",r,l,law))
                if c=='G':
                    B.append(contrast(d,"G interior minus additive",both[2][0],w,law))
                    B.append(contrast(d,"G interior minus additive local",both[2][1],r,law))
                else:
                    delta=int(((X!=Q)|(Y!=V)).sum())
                    if c in 'RP':
                        if t=='U':assert not Q.any()
                        if t=='D':assert not V.any()
                    C.append(dict(**d,code=c,XY_changed=delta,fraction=delta/n,bound=bound,
                        Xchanged=int((X!=Q).sum()),Ychanged=int((Y!=V).sum()),
                        local_changed=int((l!=r).sum()),clean=calc))
        for c,e in [('R','G'),('P','R'),('R','C')]:
            B.append(contrast(d,f"{c} minus {e}",full[c][0][0],full[e][0][0],law))
            if turnlaw:B.append(contrast(d,f"{c} minus {e} local",full[c][0][1],full[e][0][1],law))
        if q==8 and k==3 and t=='D':
            for v,h,L in [(full['R'][0][0],"R yes G no",.18),(full['G'][1][0],"G additive yes G no",.15)]:
                P.append(test(d,h,int(((v==law)&(full['G'][0][0]!=law)).sum()),L))
    assert len(P)==12
    for key,rows in [('confusion',A),('paired',B),('leakage',C),('tests',P)]:save(key,rows)
    (OUT/'decision.json').write_text(json.dumps(dict(results=P,passed=sum(r['passed'] for r in P),
        sha256=hashlib.sha256(p.read_bytes()).hexdigest()),indent=1,allow_nan=False)+'\n')
    for row in P:print(*(row[k] for k in ['kappa','law','test','hits','lower','threshold','passed']))
if __name__=='__main__':main()

