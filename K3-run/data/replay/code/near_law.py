"""T27b finite law. Compile both crossing libraries. Operations are deterministic."""
from math import sqrt
from fractions import Fraction as F
import ctypes
from pathlib import Path
import time, json, csv
import numpy as np
from scipy.fft import fftn
import tricolor as tc
from gridlaw import geom,fourier
import restore_fft as flat
import restore_exact as oracle
import tuned_moments as exact
tc.OUT=exact.BASE
lib=ctypes.CDLL(str(Path('build/near.so').resolve()))
near=lib.nearcross
near.argtypes=[ctypes.c_int]*3+[ctypes.c_void_p]*3
near.restype=ctypes.c_longlong
def new_step(n,groups,ix,rev,arr,move):
    W=np.ascontiguousarray(np.stack([np.bincount(rev,weights=x) for x in arr],axis=1))
    G=np.ascontiguousarray(groups)
    span=(n+1)**4
    out=np.empty((3,span),dtype=complex)
    count=near(n,len(G),move,G.ctypes.data,W.ctypes.data,out.ctypes.data)
    result=[];e=[]
    mask=np.ones(span,dtype=bool);mask[ix]=False
    for f in out:
        a=fftn(f.reshape((n+1,)*4),workers=1,overwrite_x=True).ravel()
        a/=span
        e.append([abs(a.imag).sum(),abs(a[mask]).sum()])
        result.append(a[ix].real.copy())
    return result,count,np.amax(e,axis=0)
def distances(p,d):
    # Retain the propagated signed difference. Report effects of all cells below cut.
    p1=p+d
    def stable(cut):
        use=(p>cut)|(p1>cut)
        left=p[use];right=p1[use]
        ds=d[use].copy()
        ds[left<0]=right[left<0]
        ds[right<0]=-left[right<0]
        h=.5*np.sum((ds/(np.sqrt(np.maximum(left,0.))+np.sqrt(np.maximum(right,0.))))**2)
        max_tail=.5*np.sum(np.abs(d[~use]))
        return h,max_tail
    h,e=stable(1e-16)
    h2,e2=stable(1e-18)
    h3,e3=stable(0.)
    return dict(TV=.5*abs(d).sum(),H2=h2,lower_window=h,full_positive=h3,tail_high=e,tail=e2,
           diagnostic=(abs(h-h2)+abs(h3-h2)+e2)/h2,negative=max(np.maximum(-p,0).sum(),np.maximum(-p1,0).sum()),
           mass=max(abs(p.sum()-1),abs(p1.sum()-1),abs(d.sum())))
def oracle_check(n,q,A,M,g):
    init,z=oracle.pulse(n,g)
    dist=oracle.flow(init,n,M)
    den=z*oracle.fact(n)**3
    return np.sum(np.abs(q-np.array([oracle.evaluate(dist.get(tuple(t),(0,0)),den)
                                      for t in A[:,(0,1,3,4)].tolist()])))
def measures(n,A,dt):
    # Independent projection using H=(2,-1,-1)/sqrt6 and (0,1,-1)/sqrt2.
    H=np.array([[2,-1,-1],[0,3**.5,-3**.5]])/np.sqrt(6)
    x,y,u,v=(sqrt(3/n)*A@np.kron(H,H).T).T
    det=x*v-y*u
    return (dt@det,dt@(det**2),dt@(det*((x**2-y**2)*v+2*x*y*u)),dt@(det*((3*u**2-v**2)*v)))
def reference(n,r):
    base,alt=exact.tile(n,0)[0],exact.tile(n,2)[0]
    a=exact.moments(n,r,[(2,alt)],base)[0]
    return [0.,float(F(a['quartic'])),a['fifth'],a['J2']/n**3]
def check(n):
    ix,A,uni,f,circ,ep=geom(n)
    groups,rev=flat.compress(n,A)
    p=fourier(tc.Q0,0,n).flat[ix].copy()
    d=fourier(tc.Q0,1,n).flat[ix].copy()-p
    records=[]
    for r in (0,1):
        start=time.monotonic()
        if not r: (out,count,e)=flat.step(n,groups,ix,rev,[uni,p,d],[0,0,1])
        else: (out,count,e)=new_step(n,groups,ix,rev,[uni,p,d],r)
        st,p0,diff=out
        stats=distances(p0,diff)
        k=exact.margin(n,r)
        err=max(oracle_check(n,z,A,k,g) for z,g in ((p0,0),(p0+diff,1))) if n==6 else 0.
        ref=reference(n,r)
        vals=measures(n,A,diff)
        dev=max(abs(x-y)/max(1.e-9,1.e-4*abs(y)) for x,y in zip(vals,ref))
        assert dev<1,(dev,vals,ref)
        station=np.abs(st-uni).sum()
        vals=dict(n=n,shift=r,states=len(ix),orbits=count,grouped=len(groups),oracle_n6=err if n==6 else '',
                  stationary=station,imaginary=e[0],off=e[1],d=vals[0],D=vals[1],J1=vals[2],J2=vals[3],
                  fraction_moment_tol=dev,norm8=8*n**6*stats['H2'],**stats)
        print(n,r,'sec',round(time.monotonic()-start,1),'tv h2 diag dev',stats['TV'],stats['H2'],stats['diagnostic'],dev,flush=True)
        assert max(ep,err,station,*e,stats['negative'],stats['mass'])<1e-8
        records.append(vals)
    geom.cache_clear()
    return records
def main():
    # Each new crossing uses the same pulse law as its flat control.
    tc.OUT.mkdir(parents=True,exist_ok=True)
    rows=[]
    for n in (6,12,18,24,36,45,51,54,57,60):
        rows.extend(check(n))
        tc.write('near.csv',rows)
    a,b=[x for x in rows if x['n']==57]
    i=16/243
    z=(1-1/sqrt(3))*sqrt(2)/18
    c=dict(H1=256/243,H2=i+120*z*z,H3=i+40*z*z)
    valid=max(a['diagnostic'],b['diagnostic'])<=.05
    tv=a['TV']/b['TV'];h=a['H2']/b['H2']
    tc.report('near.json',dict(n=57,TVratio=tv,TVpass=bool(tv>=10.),H2ratio=h,stable=bool(valid),
                 H2pass=bool(valid and h>=100),norm8=b['norm8'],rivals=c,
                 numerical_match={k:bool(valid and abs(b['norm8']/v-1)<.20) for k,v in c.items()},
                 sign_switch=bool([x['D'] for x in rows if x['shift'] and x['n']==54][0]<0<b['D'])))
if __name__=='__main__':main()

