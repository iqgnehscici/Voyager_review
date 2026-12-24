"""Check the size-dependent bounds without data and without fitted constants.
1. Every integer shape up to k=44. 2. Floating property tests including zeros.
3. At small sizes exact path-language checks are in tag_boundary.py.
"""
from pathlib import Path
import itertools,json,math
from fractions import Fraction
import numpy as np

def partitions(k,top=None):
    if k==0:
        yield ()
        return
    for a in range(min(top or k,k),0,-1):
        for p in partitions(k-a,a):
            yield (a,)+p
def active(ns):
    a=ns[::2];b=ns[1::2]
    na=sum(a);nb=sum(b);u=sum(t*t for t in a);v=sum(t*t for t in b)
    assert 0<=na-nb<=ns[0] and 0<=u-v<=ns[0]**2
    use=nb;piece=[]
    for c in a:
        piece.append(min(c,use))
        use-=piece[-1]
    assert use==0
    total=sum(t*t for t in piece)
    assert total*na**2>=nb**2*u
    # A simple gamma-only bound since nb/na >= gamma/4
    # and v >= gamma*(u+v)/2.
    assert 32*min(total,v)*(u+v)**2 >= (u+v-ns[0]**2)**3
    return piece,b

def horner(T,j):
    # a_j(x) as factor times x^2. Evaluate each quotient by
    # 1-cos(2g arcsin(x))=2x^2 U_(g-1)(sqrt(1-x^2))^2.
    a=np.sqrt(np.maximum(0.,1-T))
    m=np.zeros_like(a);v=np.ones_like(a);sum_=np.zeros_like(a)
    for g in range(1,j+1):
        sum_+=8/np.pi*v**2/(4*g*g-1)
        m,v=v,2*a*v-m
    return sum_
def error(x,w,j):
    R=np.sum(x*x,axis=1)
    v=np.abs(x)
    a,b=np.maximum(x,0),np.maximum(-x,0)
    z=(x/w)**2
    t=w*z*horner(z,j)
    e=4/(np.pi*(2*j+1))
    assert np.all(t>=-1.e-13) and np.max(t-v)<2.e-10
    assert np.max((v-t)/w)<=e+2.e-10
    pp,pm=(t+x)/2,(t-x)/2
    h=horner(R,j)
    r=np.sqrt(R); f=np.divide(1.,r,out=np.zeros_like(r),where=r>0.)
    # Frobenius norm through contractions.
    def dot(a,b):return (a*b).sum(1)
    Q2=h*h*dot(pp,pp)*dot(pm,pm);U2=f*f*dot(a,a)*dot(b,b)
    gap2=np.maximum(0.,Q2+U2-2*f*h*dot(a,pp)*dot(b,pm))
    D=np.minimum(dot(a,a),dot(b,b))
    assert (D<=2*U2+1.e-12).all() and (U2<=D+1.e-12).all()
    assert max(gap2)<=(1.5*e+1.e-12)**2
    return float(max(gap2)**.5/(1.5*e))
def main():
    shapes=0
    for k in range(4,45):
        for p in partitions(k):
            if len(p)<2:continue
            active(p);shapes+=1
    count=0;bound=0
    rng=np.random.default_rng(620469)
    for B in (2,3,4,8,64,512,1000):
        for scale in (0.,1.,2.):
            n=np.round(np.exp(rng.uniform(size=B)*scale*4));w=n/np.linalg.norm(n)
            x=rng.uniform(-1,1,(512,B))*w
            x[:5]=np.array([[0.],[1.],[-1.],[1.e-13],[-.12]])*w
            x[5:14]=rng.choice([-1.,1.],(9,B))*w
            x[14:20]=rng.choice([-1.,1.],(6,B))*1.e-12*w
            for j in (1,2,3,8,16):
                bound=max(bound,error(x,w,j));count+=len(x)
    r=dict(checked_partitions=shapes,max_k=44,random_seed=620469,total_float_cases=count,
        max_error_relative_to_upper=bound)
    print(r)
    Path('checks/occupancy.json').write_text(json.dumps(r,indent=2)+'\n')
if __name__=='__main__':main()

