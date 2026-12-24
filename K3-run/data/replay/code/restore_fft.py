"""T20 oracle. Deterministic Fourier orbit contraction. Run from Voyager-R2.
Compile c++ -std=c++17 -O3 -fPIC -ffp-contract=off -shared code/restore_kernel.cpp -o build/restore.so
"""
import tricolor,ctypes,time,math,os,sys
from tricolor import *
from gridlaw import geom,fourier
from restore_exact import checks
from scipy.fft import fftn
tricolor.OUT=Path('results/flow')
so=ctypes.CDLL(str(Path('build/restore.so').resolve()))
fn=so.restore
fn.argtypes=[ctypes.c_int]*3+[ctypes.c_void_p]*4
fn.restype=ctypes.c_longlong
lim=sqrt(pi/2)/math.e
def compress(n,A):
    V=A.reshape((-1,3,3)).astype('int64')
    B=np.sort(V[:,:,0]*(n+2)+V[:,:,1],axis=1)
    w=(n+2)**2
    _,idx,rev=np.unique(B[:,0]*w*w+B[:,1]*w+B[:,2],return_index=True,return_inverse=True)
    return B[idx].astype('int32'),rev
def step(n,groups,ix,rev,arr,hidden):
    W=np.ascontiguousarray(np.stack([np.bincount(rev,weights=x) for x in arr],axis=1))
    G=np.ascontiguousarray(groups)
    h=np.array(hidden,dtype='int32')
    span=(n+1)**4
    ns=len(arr)
    out=np.empty((ns,span),dtype=complex)
    l=fn(n,len(groups),ns,G.ctypes.data,h.ctypes.data,W.ctypes.data,out.ctypes.data)
    result=[];err=np.zeros(2)
    mask=np.ones(span,dtype=bool);mask[ix]=False
    for i in range(ns):
        f=fftn(out[i].reshape((n+1,)*4),workers=1,overwrite_x=True).ravel()
        f/=span
        err=np.maximum(err,[abs(f.imag).sum(),abs(f[mask]).sum()])
        result.append(f[ix].real.copy())
    return result,l,err
def test(n):
    start=time.monotonic()
    exact=checks(n)[1] if n<=6 else {}
    ix,A,uni,f,circ,ep=geom(n)
    det=f[:,0]*f[:,3]-f[:,1]*f[:,2]
    qr=2-(f*f).sum(1)+det*det
    ell=2/(9*(n-1)**2)
    groups,rev=compress(n,A)
    qset=QS if n in [6,12,18,24] else [Q0]
    rec=[];nums=[]
    def m0(q,g):
        return fourier(q,g,n).flat[ix].copy()
    x={'uniform':uni}
    for q in qset:
        x[q,0]=m0(q,0)
        for g in ([.5,1.] if q==Q0 and n<=24 else [1.]):
            x[q,g]=m0(q,g)-x[q,0]
    for h in range(1,1+(4 if n<=6 else 3 if n<=15 else 2)):
        if h>1:x={k:v for k,v in x.items() if k!='uniform' and k[0]==Q0 and (k[1]!=.5 or h<=2 or n<=6)}
        ks=list(x)
        hidden=[k!='uniform' and k[1]!=0 for k in ks]
        y,num,err=step(n,groups,ix,rev,[x[k] for k in ks],hidden)
        invariant=0.
        for k,a,sg in zip(ks,y,hidden):
            if k=='uniform':
                invariant=abs(a-uni).sum()
                continue
            # Propagate (alt-base)/ell**h separately; analytically zero mass and row margins.
            x[k]=a/ell if sg else a
        nums.append(dict(n=n,h=h,states=len(ix),grouped=len(groups),orbits=num,
             imaginary=err[0],offlattice=err[1],stationarity=invariant if h==1 else '',
             uniform_mass=ep,elapsed=round(time.monotonic()-start,2)))
        for k in ks:
            if k=='uniform' or k[1]==0:continue
            q,g=k
            alpha,r=params(q,g)
            p0=x[q,0];delta=x[k]
            pa=p0+delta*ell**h
            # no clipping, all finite precision artifacts reported
            ratio=abs(delta).sum()/2
            d4=qr@delta
            # General n and q: single-tile variance change alpha*r; direct ∆ E det²=27q²(h−q²)
            target=6*(alpha*r)**2*(1-1/n)+27*q*q*(q**(2*(1-g))-q*q)/n
            t_ref=abs(p0-uni).sum()/2
            t_alt=abs(pa-uni).sum()/2
            mar=np.bincount(A[:,0]*(n+1)+A[:,1],weights=delta)
            rec.append(dict(n=n,h=h,q=q,g=g,alpha=alpha,rho=r,ell=ell,TV=ratio*ell**h,
                rescaled=ratio,limit=lim*(alpha*r)**2,tol=abs(ratio-lim*(alpha*r)**2),
                eq_ref=t_ref,eq_alt=t_alt,n2eq_ref=t_ref*n*n,n2eq_alt=t_alt*n*n,
                mass_error=max(abs(p0.sum()-1),abs(pa.sum()-1)),negative_mass=max(-np.minimum(0,p0).sum(),-np.minimum(0,pa).sum()),
                rescaled_mass=abs(delta.sum()),rescaled_row_L1=abs(mar).sum(),rescaled_area=abs(det@delta)/2,
                D_difference_over_factor=d4,D_target=target,Drel=abs(d4/target-1),
                direct_L1=abs(delta-exact[g,h]/ell**h).sum() if n<=6 and q==Q0 else '',
                trial10_limit=4*norm.ppf(.9)**2/(3*r**4*ell**(2*h)) if q==Q0 else ''))
        print('depth',n,h,'t',nums[-1]['elapsed'],'tv/ell^h',rec[-1]['rescaled'],
            'D-rel',rec[-1]['Drel'],'row',rec[-1]['rescaled_row_L1'],'tail',err,'stationary',invariant,flush=True)
    return rec,nums
def summarize(rec,nums):
    write('orthogonal.csv',rec)
    write('fft_audit.csv',[{k:v for k,v in a.items() if k!='elapsed'} for a in nums])
    out={}
    for k in ['mass_error','rescaled_mass','negative_mass','rescaled_row_L1','rescaled_area','Drel','direct_L1','imaginary','offlattice','stationarity']:
        take=rec if k in rec[0] else nums
        worst=max((r for r in take if r[k]!=''),key=lambda r:r[k],default=None)
        if worst is not None:out[k]=[worst[k],worst['n'],worst['h']]
    out['tests']=[x['tol'] for x in rec if x['n']==45 and x['g']==1]
    out['records']=[len(rec),len(nums)]
    return out
if __name__=='__main__':
    ns=[int(z) for z in sys.argv[1:]] or [3,6,9,12,15,18,21,24,27,36,45]
    rec=[];nums=[]
    for n in ns:
        a,b=test(n);rec+=a;nums+=b
        geom.cache_clear()
        out=summarize(rec,nums)
    report('orthogonal.json',out)
    assert out['mass_error'][0]<2e-9 and out['rescaled_mass'][0]<1e-5 and out['Drel'][0]<.001
