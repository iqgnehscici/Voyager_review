"""Exhaust unweighted networks for a single driven face. Full determinants,
with no divided differences. Save one row per marked network and time/strength.
"""
from ports import *
def design(n,w):
    a,U=la.eigh(lap(n,w))
    if a[1]<1.e-10:return
    Z=wedge(U[:,1:]); x=np.array([a[i+1]+a[j+1] for i,j in pairs(n-1)])
    u=(Z.T@bd(n,[(0,1,2)])).ravel()/np.sqrt(3)
    same=all(w.get((0,l),0)==w.get((1,l),0)==w.get((2,l),0) for l in range(3,n))
    use=np.abs(u)>1.e-8; xmin=min(x[use])
    low=use&(x<=xmin+1.e-8)
    if same:
        assert la.norm((x-xmin)*u)<1.e-11
        return True,x,u,None
    inds=pairs(n-1)
    candidates=[(i,j) for i in np.flatnonzero(low) for j in np.flatnonzero(use&~low)
                if set(inds[i])&set(inds[j])]
    assert candidates
    pick=max(candidates,key=lambda ij:abs(u[ij[0]]*u[ij[1]])*(x[ij[1]]-xmin))
    return False,x,u,pick
def check(n,w,host):
    d=design(n,w)
    if d is None:return []
    same,x,u,ij0=d
    rows=[]
    for g in (.25,.75,1.):
        A=np.diag(x);H=A-6*g*np.outer(u,u)
        eig,V=la.eigh(H)
        for t in (.05,.5,2.):
            T=(V*np.exp(-t*eig))@V.T-np.diag(np.exp(-t*x))
            y=la.eigvalsh(T)
            if same:
                assert y[0]>-2e-12
                extra=dict(low=float(y[0]),high=float(y[-1]),det=None,i='',j='',small=False)
            else:
                i,j=ij0
                u2=T[np.ix_(ij0,ij0)];r=np.linalg.eigvalsh(u2)
                extra=dict(low=r[0],high=r[1],det=np.linalg.det(u2),i=i,j=j,small=(r[0]>-2.e-13 or r[1]<2.e-13))
            rows.append(dict(n=n,host=host,same=same,g=g,t=t,**extra))
    return rows
def hp(n,w,g,t):
    mp.mp.dps=70
    a,U=mp.eigsy(mp.matrix(lap(n,w).tolist()))
    ij=pairs(n-1)
    def area(i,j):
        return ((U[0,i]-U[1,i])*(U[1,j]-U[2,j])-(U[1,i]-U[2,i])*(U[0,j]-U[1,j]))/mp.sqrt(3)
    u=mp.matrix([area(i+1,j+1) for i,j in ij])
    x=[a[i+1]+a[j+1] for i,j in ij]
    xmin=min(b for v,b in zip(u,x) if abs(v)>mp.mpf('1e-40'))
    cases=[(i,j) for i,ei in enumerate(ij) for j,ej in enumerate(ij) if abs(u[i]*u[j])>mp.mpf('1e-35') and set(ei)&set(ej) and x[j]-xmin>mp.mpf('1e-28') and abs(x[i]-xmin)<mp.mpf('1e-28')]
    i,j=max(cases,key=lambda ij:abs(u[ij[0]]*u[ij[1]])*(x[ij[1]]-xmin))
    D=mp.expm(-t*(mp.diag(x)-6*g*(u*u.T)))-mp.diag([mp.exp(-t*v) for v in x])
    y=D[i,i]*D[j,j]-D[i,j]**2
    assert y<0
    return float(y)
def go():
    rows=[];summary=[]
    for n in (4,5,6):
        face=edges((0,1,2))
        free=[e for e in pairs(n) if e not in face]
        for bits in it.product([0,1],repeat=len(free)):
            w=dict.fromkeys(face+[e for e,f in zip(free,bits) if f],1)
            name=''.join(map(str,bits))
            rr=check(n,w,name)
            for r in rr:
                if r['small']:r.update(independent_det=hp(n,w,r['g'],r['t']))
            rows+=rr
        for same in (True,False):
            q=[r for r in rows if r['n']==n and r['same']==same]
            summary.append(dict(n=n,same=same,graphs=len(q)//9,settings=len(q),check=sum(r['small'] for r in q),minneg=min(r['low'] for r in q),maxneg=max(r['low'] for r in q),maxpos=max(r['high'] for r in q)))
    save('ports_hosts',rows);save('ports_summary',summary)
    print(summary)
if __name__=='__main__':go()
