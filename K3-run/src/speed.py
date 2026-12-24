from hard import *
from concurrent.futures import ThreadPoolExecutor
warm=Path('data/bench-grow')
def bench(u):
    eta,num=u
    x,z,L=grow(eta,num,warm/(str(eta)+'-'+str(num)),'benchmark')
    x%=L
    v=velocities(len(z),'speed',eta,num)
    sched=[(.27,44),(.235,72),(.36,32),(.315,48),(.39,60),(.27,72)]
    t=time.perf_counter()
    X,V,S=simulate(x,z,L,v,[1,10,20,50],thermo=seed('temp',eta,num))
    overlap_check(X[-1],z,L)
    print('NVT',eta,num,round(time.perf_counter()-t,3),S[-1,:6],flush=True)
    x=X[-1]%L
    for k in range(len(sched)):
        sk,f=sched[(k+num)%len(sched)]
        t=time.perf_counter()
        X,V,S=simulate(x,z,L,v,[.05,1,5,10,20],skin=sk,factor=f)
        dt=time.perf_counter()-t
        overlap_check(X[-1],z,L)
        print('NVE',eta,num,sk,f,round(dt/20,6),round(dt*1e9/S[-1,2],1),round(S[-1,2]/20),round(S[-1,7]/20),S[-1,5],flush=True)
    for k in range(3):
        t=time.perf_counter()
        X,V,S=simulate(x,z,L,v,[1,20,100,200],thermo=seed('temp',eta,num,k))
        overlap_check(X[-1],z,L)
        print('long NVT',eta,num,k,round(time.perf_counter()-t,3),S[-1,:6],flush=True)
        x=X[-1]%L;v=V[-1]
with ThreadPoolExecutor(2) as pool:
    list(pool.map(bench,[(.58,0),(.55,1)]))
