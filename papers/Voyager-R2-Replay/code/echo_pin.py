"""T38b. Check the contact kernel, crossover sizes and finite ratio without power-law fitting."""
from echo_core import *
from scipy.optimize import brentq
from scipy.special import i0e
from scipy.integrate import quad
from math import pi,sqrt,exp
import mpmath as mp
def modes(L,d,c):
    k=np.arange(L//2+1)
    m=np.ones_like(k)*2;m[(k==0)|(k*2==L)]=1
    rate=8*c*np.sin(pi*k/L)**2
    indices=np.array(list(combinations(range(len(k)+d-1),d)))-np.arange(d)
    weight=np.prod(m[indices],axis=1)
    if d==2:weight*=np.where(indices[:,0]==indices[:,1],1,2)
    if d==3:
        unique=1+(np.diff(indices,axis=1)!=0).sum(1)
        weight*=np.choose(unique-1,[1,3,6])
    assert sum(weight)==L**d
    return np.sum(rate[indices],axis=1), weight/float(L**d)
def root(r,m,g):
    assert r[0]==0
    return brentq(lambda x:6*g*np.sum(m/(r+x))-1,3*g*m[0],6*g*1.01,xtol=1e-24,rtol=1e-14)
def dim2(g):
    mp.mp.dps=90
    g=mp.mpf(str(g))
    def eq(u):
        x=mp.exp(u)/4
        G=mp.ellipk((2/(2+x))**2)/(2*mp.pi*(2+x))
        return 6*g*G-1
    asym=mp.log(64)-4*mp.pi/(3*g)
    z=mp.findroot(eq,(asym-1,asym+1),tol=mp.mpf('1e-50'))
    return dict(g=float(g),root=float(mp.exp(z)),ratio=float(mp.exp(z-asym)),error=float(abs(mp.expm1(z-asym))),
                residual=float(abs(eq(z))))
def dc3(x=0.):
    # u=4t. The scaled large-u limit is evaluated at s=1/sqrt(u).
    fun=lambda u:i0e(u)**3*exp(-x*u/4)
    def h(s):
        if s==0:return 0 if x else 2/(2*pi)**1.5
        return 2*fun(1/s**2)/s**3
    a=quad(fun,0,1,epsabs=1e-14,epsrel=3e-14)[0]
    b=quad(h,0,1,epsabs=1e-14,epsrel=3e-14,limit=200)[0]
    return (a+b)/4
def other3(A=5000.):
    v=quad(lambda u:i0e(u)**3,0,A,epsabs=1e-13,epsrel=5e-14,limit=200)[0]
    for j,coef in enumerate([1.,3/8,33/128, (3*225+6*9*3+6)/3072.]):
        v+=(2*pi)**(-1.5)*coef*A**(-j-.5)/(j+.5)
    return v/4
def infinite3(g):
    return brentq(lambda x:6*g*dc3(x)-1,0,6*g,xtol=2e-15)
def main():
    line=[];cube=[];high=[]
    for n in [16,64,256,1024]:
        r,m=modes(n,1,1.)
        for g in [.1,.5,1.]:
            a=root(r,m,g);b=sqrt(16+36*g*g)-4
            line.append(dict(n=n,g=g,lam=a,limit=b,err=abs(a/b-1)))
    for c in [10,100,1000]:
        a=root(*modes(16,1,c),1.)
        high.append(dict(c=c,n=16,g=1,lam=a,limit=.375,err=abs(a/.375-1)))
    two=[dim2(x) for x in [.5,.35,.25,.15,.1]]
    I=dc3();I2=other3()
    W=1.516386059151978
    gc=1/(6*I)
    xx=[.5,.9,1.,1.1,2.]
    inf={x:infinite3(gc*x) if x>1 else 0 for x in xx}
    for L in [4,8,16,32,64,128]:
        r,m=modes(L,3,1.)
        for x in xx:
            g=x*gc;a=root(r,m,g)
            b=(6*g/((1-x)*L**3)) if x<1 else inf[x]
            cube.append(dict(L=L,n=L**3,rel=x,g=g,lam=a,inf=inf[x],leading=b,
                        err=abs(a/b-1) if b else '',lam_Lsq=a*L**2))
    # Tail of R_inf - R(T), by union bound inside the renewal series.
    tail=[]
    for beta in (.5,.9):
        for T in (1e2,1e4,1e6,1e8):
            A=(sqrt(pi)/(2*sqrt(8)))**3
            simple=2*A/(I*sqrt(T))*beta*sqrt(1+beta)/(1-beta)**2.5
            laplace=(1/(1-beta)-1/(1-beta*dc3(1/T)/I))/(1-exp(-1))
            tail.append(dict(rel=beta,T=T,limit=1/(1-beta),upper_simple=simple,upper_laplace=laplace,
                             lower=max(1,1/(1-beta)-min(simple,laplace))))
    sweep=[]
    for L,d,c,gs in [(16,1,.25,[0,.5,1]),(64,1,.25,[0,1]),(4,3,.4,[0,1]),(4,3,1.,[0,1])]:
        r,m=modes(L,d,c)
        n=L**d
        for g in gs:
            G=lap(n,torus(L,d,c))
            A=twomat(G,np.zeros(n),g*np.ones(n))
            # y_i=exp(-r_i*) convolved with R. y'=1-r_i y_i+6g m.y.
            Z=np.zeros((len(m)+1,)*2)
            Z[:-1,-1]=1
            Z[:-1,:-1]=6*g*m-np.diag(r)
            for t in [.05,.15,.4,.8,1.6,3.2,6.4]:
                a=np.sum(expm_multiply(t*A,np.eye(n).ravel()))/n
                b=1+6*g*(m@expm(t*Z)[:-1,-1])
                u=exp(-6*t)
                sweep.append(dict(L=L,d=d,c=c,g=g,T=t,F=a*u,U=u,gap=(a-1)*u,R=a,
                                  renewal=b,err=abs(b/a-1)))
    for k,p in [('line',line),('fast',high),('plane',two),('cube',cube),('tail',tail),('sweep',sweep)]:save(k,p)
    result=dict(gc=gc,I=I,watson_error=abs(2/W-gc),quadrature_diff=abs(I-I2),
             line_error=max(p['err'] for p in line if p['n']==1024),
             plane_error=two[-1]['error'],fast_error=high[-1]['err'],
             sweep_error=max(p['err'] for p in sweep),
             cube_error=max(p['err'] for p in cube if p['L']==128 and p['rel'] in [.5,2.]))
    result.update(passed=all([result['line_error']<1e-10,result['plane_error']<1e-6,result['watson_error']<1e-7,
                           result['fast_error']<.01,result['cube_error']<.1]))
    dump('pin',result);print(result)
if __name__=='__main__':main()
