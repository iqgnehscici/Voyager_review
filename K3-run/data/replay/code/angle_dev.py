"""Exploratory search, not a registration. Arbitrary steady swaps. Spectral moment sums."""
from photo_core import *
from itertools import permutations
from functools import lru_cache
def measure(L,mat,col,base_times):
    A=np.eye(3)[col]
    K=np.kron(A,A)
    Ld,U=np.linalg.eigh(L);Hd,V=np.linalg.eigh(mat.toarray())
    Ld=np.minimum(Ld,0);Hd=np.minimum(Hd,0)
    Z=U.T@A;W=V.T@K
    E=np.einsum("ni,tn,nj->tij",Z,np.exp(np.outer(base_times,Ld)),Z)
    T=np.einsum("ni,tn,nj->tij",W,np.exp(np.outer(base_times,Hd)),W)
    Cov=T.reshape(len(E),3,3,3,3)-np.einsum('tac,tbd->tabcd',E,E)
    ed=len(col)-np.trace(E,axis1=1,axis2=2)
    trial=[]
    for a,b in [(1,2),(0,2),(0,1)]:
        sym=Cov[:,a,a,a,a]+Cov[:,b,b,b,b]-2*Cov[:,a,b,a,b]
        rev=Cov[:,a,b,b,a]
        skew=Cov[:,a,a,b,b]+Cov[:,b,b,a,a]-2*rev
        ok=skew>1.e-6
        assert min(skew)>-1.e-7 and min(sym)>-1.e-7
        if ok.any():
            f=np.where(ok)[0];j=f[np.argmin(sym[f]/skew[f])]
            trial.append((sym[j]/skew[j],dict(a=a,b=b,ed=ed[j],time=base_times[j],sym=sym[j],skew=skew[j])))
    return min(trial,key=lambda x:x[0]) if trial else (np.inf,None)
def main():
    R=np.random.default_rng(621447)
    log=[];out=ROOT/'results'/'rare'
    for n in [3,4,5,6,7,9,12]:
        arr=[];best=1.e20
        for j in range(500):
            f=R.uniform(.05,1);v=R.uniform(0,10)
            links=[(k,np.exp(-v*R.random())) for k in combinations(range(n),2) if R.random()<=f]
            if not links:continue
            base=np.arange(n)%3
            if R.random()<.5:base[3:]=0
            col=R.permutation(base)
            a,d=measure(*full(n,links),col,np.geomspace(.01,1000,31))
            if d is None:continue
            if a<best:
                which=dict(n=n,j=j,col=list(map(int,col)),links=links,**d)
                best=a
            arr.append(a)
        res=dict(total=len(arr),minimum=best,p01=np.quantile(arr,.01),num_below=int(np.sum(np.array(arr)<1.-1.e-7)),best=which)
        print(n,res['total'],best,res['num_below'])
        log.append(res)
    (out/'angle_dev.json').write_text(json.dumps(log,indent=1)+'\n')
if __name__=='__main__':main()

