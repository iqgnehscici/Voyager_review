"""T39b. Two translation modes give all second moments without fitting any reaction rates."""
from photo_core import *
from functools import lru_cache
def build(l,th,up):
    N=l*l
    colors=np.array([(i//l-i%l)%3 for i in range(N)])
    def f(i,j):return (i%l)*l+j%l
    def diff(x,y):return f(x//l-y//l,x%l-y%l)
    faces=[]
    for i,j in product(range(l),repeat=2):
        faces.append((f(i,j),f(i+1,j),f(i,j+1)))
        if not up:faces.append((f(i+1,j+1),f(i,j+1),f(i+1,j)))
    ev=[a for x in faces for a in face(x,th,1/(3 if up else 6))]
    inc=[[] for _ in range(N)]
    for j,(p,w) in enumerate(ev):
        for a in p:inc[a].append(j)
    R=[];C=[];V=[];P=[]
    for r in range(N):
        for k in sorted(set(inc[0]+inc[r])):
            p,w=ev[k]
            def adv(i):return p[(p.index(i)+1)%len(p)] if i in p else i
            i,j=adv(0),adv(r)
            R.append(r);C.append(diff(j,i));V.append(w);P.append(2*colors[i]%3)
    v=np.exp(2j*np.pi*colors/3)
    mat=[]
    for twist in (False,True):
        U=V if not twist else np.array(V)*np.exp(2j*np.pi*np.array(P)/3)
        L=sp.coo_matrix((U,(R,C)),shape=(N,N)).tocsr()-sp.diags(np.bincount(R,V))
        assert abs(L-L.T.conjugate()).max()<1.e-12
        mat.append(L)
    small=full(N,ev) if l==6 else None
    return v,mat,colors,small
def reduced(l,params,x):
    v,(L,F),colors,p=params
    N=l*l;n=N//3
    a=expm_multiply(x*L,v,traceA=x*L.diagonal().sum())
    b=expm_multiply(x*F,v,traceA=x*F.diagonal().sum())
    # Work with differences, since |Z(0)|^2=n^2.
    dZ=(np.vdot(v,a-v)*N/9).real
    dY=(np.dot(v,a-v)*N/9).real
    dzz=(np.vdot(v,b-v)*N/9).real
    D=2*n*(-np.expm1(-3*x))
    A=2*dY;J2=dZ-dzz;vD=2*(dZ+dzz)-4*n*n*np.expm1(-6*x)
    y=dict(D=D,A=A,J2=J2,varD=vD,gap=A-J2-(D*D+vD)/(2*(6*n-1)),biasgap=A-J2-vD/2)
    err=''
    if p is not None:
        Z,u=pair([(p[0]*x,p[1]*x)],colors)
        err=max(abs(y[k]-u[k]) for k in y)
        assert err<3e-8, (l,x,y,u,err)
    return dict(**y,err=err)
def run():
    a=[]
    for l in (6,12,24,48):
        n=l*l//3
        for up,th in ((0,0.),(0,.25),(0,1.),(1,0.)):
            grid=build(l,th,up)
            for x in (.0001,.001,.01,.03,.1,.3,1.,2.):
                h=reduced(l,grid,x)
                pA=(8*n*x*x if th==0 else 6*n*x*th)
                pJ=3*n*x if th==0 else 3*n*x*(1-th)
                a.append(dict(l=l,theta=th,up=up,x=x,n=n,**h,ratioA=h['A']/pA,ratioJ=h['J2']/pJ if pJ>0 else ''))
                if l==48 and x==.0001:
                    assert abs(h['A']/pA-1)<.005
                    if not th:assert abs(h['J2']/pJ-1)<.005
                if th==1:
                    assert abs(h['biasgap'])<1e-6 and h['gap']>-1e-6
    save('torus',a)
    d=[]
    for j in a:
        if not j['up']:continue
        other=next(k for k in a if k['l']==j['l'] and k['x']==j['x'] and not k['up'] and not k['theta'])
        d.append(dict(l=j['l'],x=j['x'],**{k:(j[k]-other[k])/j['n'] for k in ['A','J2','varD']}))
    save('torus_diff',d)
    print('max direct error:',max(x['err'] or 0 for x in a))
    for y in a:
        if y['l']==48 and y['x']==1e-4:print(y)
    for k in d[-8:]:print(k)
if __name__=='__main__':run()
