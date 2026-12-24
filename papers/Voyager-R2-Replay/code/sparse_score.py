"""T19C. Frozen signed-pair score on fresh releases. No fitted threshold."""
from tricolor import *
DRAWS=4096
def hsample(Y,k,rng):
    # Y: category counts, independently sample exactly k from each row
    f,c=Y.shape
    M=Y.sum(1);V=np.empty_like(Y)
    r=np.full(f,k,dtype=int)
    for j in range(c-1):
        x=rng.hypergeometric(Y[:,j],M-Y[:,j],r)
        r-=x;M-=Y[:,j];V[:,j]=x
    V[:,-1]=r
    assert np.min(r)>=0 and not np.any(V>Y)
    return V
def score(X):
    # 9 categorical counts arranged destination by source
    V=X.reshape((-1,3,3))
    def cross(a,b):
        return a[:,0]*(b[:,1]-b[:,2])+a[:,1]*(b[:,2]-b[:,0])+a[:,2]*(b[:,0]-b[:,1])
    return 3*(cross(V[:,0],V[:,1])+cross(V[:,1],V[:,2])+cross(V[:,2],V[:,0]))
def simulate(n,mode,s,arm):
    N=3*n
    k=2 if mode==0 else math.isqrt(N)
    eta=k/N
    b2=k*(k-1)/(N-1)**2 if mode!=2 else N*eta**2/(N-1)
    L=round(s/b2)
    rng=np.random.default_rng([53107,n,mode,s,arm])
    c0=2/9*(1+2/(N-1));delta=2/(3*(N-1))
    if mode==0:
        h=rng.multinomial(L,[c0+delta*arm,c0-delta*arm,1-2*c0],size=DRAWS)
        z=3*(h[:,0]-h[:,1])
        r=L*k*(k-1)
        ll=h[:,0]*np.log1p(delta/c0)+h[:,1]*np.log1p(-delta/c0)
        exactloss=abs((ll>0).astype(float)+.5*(ll==0)-arm)
    else:
        b=max(1,24576//L)
        z=np.empty(DRAWS,dtype=np.int64);r=z.copy()
        for i in range(0,DRAWS,b):
            t=min(DRAWS-i,b)
            Y=batch_counts(t*L,n,Q0,arm,rng).reshape((-1,9))
            if mode==1:
                X=hsample(Y,k,rng)
                r[i:i+t]=L*k*(k-1)
            else:
                X=rng.binomial(Y,eta)
                h=X.sum(1)
                r[i:i+t]=(h*(h-1)).reshape((t,L)).sum(1)
            z[i:i+t]=score(X).reshape((t,L)).sum(1)
    v=z*(N-1)
    loss=abs((v>r).astype(float)+.5*(v==r)-arm)
    return loss,(exactloss if mode==0 else None),L,b2,k,z.mean()/L,r.mean()/L if mode else r/L
def run():
    rows=[]
    for n,mode,s in it.product((12,48,192),range(3),(1,4)):
        a,a0,L,b2,k,e0,v0=simulate(n,mode,s,0)
        b,b0,_,_,_,e1,v1=simulate(n,mode,s,1)
        pred=ndtr(-sqrt(L*b2/2))
        obs=(a.mean()+b.mean())/2
        row=dict(n=n,N=n*3,mode=mode,k=k,s=s,L=L,beta2=b2,reps=DRAWS,
               target=pred,error=obs,se=.5*np.hypot(eber(a),eber(b)),delta=obs-pred,
               score0=e0,score1=e1,target1=2*v1/(3*n-1),
               false_alarm=a.mean(),miss=b.mean(),LR=(.5*(a0.mean()+b0.mean()) if mode==0 else ''),
               LRse=(.5*np.hypot(eber(a0),eber(b0)) if mode==0 else ''))
        print(n,mode,s,L,obs,pred,flush=True)
        rows.append(row)
    write('sparse.csv',rows)
    z=[abs(r['delta']) for r in rows if r['n']==192]
    report('sparse.json',dict(max_error=max(z),within=sum(x<=.025 for x in z),
                               releases=sum(2*r['L']*DRAWS for r in rows),
                               rows=len(rows),largest_se=max(r['se'] for r in rows)))
if __name__=='__main__':
    import math
    # unit hand checks of orientation
    assert np.array_equal(score(D.reshape(6,-1)),[9,9,9,-9,-9,-9])
    run()
