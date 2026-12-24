"""T20B. Multicolor release endpoints after a change of partition. PCG64."""
import tricolor
from tricolor import *
from sparse_score import hsample
tricolor.OUT=Path('results/flow')
L=32768
H9=np.array([[1,2,0],[2,1,0],[0,0,3]])*3
G9=np.array([[2,1,0],[0,2,1],[1,0,2]])*3
views={f't{t}':[np.eye(3,dtype=int)*3*t+3-t] for t in range(4)}
views.update(H=[H9],G=[G9],HG=[G9,H9],GH=[H9,G9])
def move(rng,K,M,n):
    R=np.zeros_like(K)
    for j in H:
        x=K[:,j,:].copy()
        for i in range(2):
            k=int(M[i,j]*n//9)
            if k==n or (k>0 and k==x[0].sum()):v=x.copy()
            elif k==0:continue
            else:v=hsample(x,k,rng)
            x-=v
            R[:,i,:]+=v
        R[:,2,:]+=x
    assert np.all(R.sum(1)==n) and np.all(R.sum(2)==n) and R.min()>=0
    return R
def simulate(n,g):
    rng=np.random.default_rng([53108,n,g])
    X=batch_counts(L,n,Q0,g,rng)
    outputs={}
    for name,ops in views.items():
        R=X
        M=np.eye(3)
        for step in ops:
            R=move(rng,R,step,n)
            M=(step/9)@M
        r=np.linalg.det(M)
        P=powers(R,n)
        area=(P[:,0]-P[:,1])/4
        assert np.max(abs(np.linalg.det(R.astype(float))*1.5/n**2-area))<2e-10
        outputs[name]=np.column_stack([area,rule(P,r)]),r
    return outputs
def main():
    a=[];summ={}
    t=norm.ppf(1-.01/48)
    for n in (18,54,162):
        x=simulate(n,0);y=simulate(n,1)
        for name in views:
            p,r=x[name];q,_=y[name]
            diff=q.mean(0)-p.mean(0)
            err=np.hypot(eber(q),eber(p))
            z=(diff[0]-r)/err[0]
            a.append(dict(n=n,name=name,rho=r,nrelease=L,det_half_diff=diff[0],
                  se=err[0],se_multiple=z,lower=diff[0]-t*err[0],upper=diff[0]+t*err[0],
                  covers=abs(z)<=t,learned_gap=diff[1],gap_se=err[1],
                  prediction=tv(r),gap_deviation=abs(diff[1]-tv(r)),
                  finite_target=(abs(diff[1]-tv(r))<=.045) if n==162 and name in ('t1','t2','t3') else ''))
    write('mean_shift.csv',a)
    report('mean_shift.json',dict(t=t,covered=sum(x['covers'] for x in a),N=len(a),
      maxz=max(abs(x['se_multiple']) for x in a),practical=sum(1 for x in a if x['finite_target']),
      gap=[round(x['gap_deviation'],6) for x in a if x['finite_target']!=''],
      H=[float(x['det_half_diff']) for x in a if x['name']=='H']))
if __name__=='__main__':main()
