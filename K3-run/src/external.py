"""Separate, descriptive pilots on archived trajectories."""
from archives import *
from pilot import pilot,report
from waves import match_single,report_waves
from measure import average_graph
import k3_tools as k
import sys
def gb_load(t,i,tc):
    f=Path(f'data/GB/{t}/{i:04}_{tc:02}.npz')
    with np.load(f) as d:return d['x'],d['types'],float(d['box']),d['u'],float(d['lag'])
def hs_load(t):
    root=Path('data/HSpub')
    with np.load(root/'base.npz') as f:
        x,z,L=f['x'],f['types'],float(f['box'])
    u=np.stack([np.load(root/str(t)/f'{j:02}.npy')for j in range(1,51)])
    return x,z,L,u,t
def hard_pilot():
    assert Path('data/HSpub/audit.json').exists()
    for t in [10000,1,100000]:
        x,z,L,u,lag=hs_load(t)
        c=k.cells_at(x,L,12);G=average_graph(x,L,nn=12)
        print(now(),'scoring HS',t,flush=True)
        pilot('HSpub',str(t),1001,x,z,L,u,lag,c,G)
        report('HSpub',str(t),[1001])
        print(now(),'waves HS',t,flush=True)
        match_single('HSpub',str(t),1001,x,z,L,u,lag,c,G,stress=(t==10000))
        report_waves('HSpub',str(t),[1001])
def bench(t,split,additional=True):
    assert Path(f'data/GB/{t}/audit.json').exists()
    nt=300 if t=='23' else 3000
    ids=list({'train':range(1,int(nt*.4)+1),'val':range(int(nt*.4)+1,nt//2+1),'test':range(nt//2+1,nt+1)}[split])
    for tc in ([40,5] if t=='23' else [5,1]):
        tag=f'{t}-{tc:02}-{split}'
        print(now(),'GB',tag,len(ids),flush=True)
        for h,i in enumerate(ids):
            x,z,L,u,lag=gb_load(t,i,tc)
            c=k.cells_at(x,L,4);G=average_graph(x,L,nn=6)
            pilot('GB',tag,i,x,z,L,u,lag,c,G)
            if h%100==0:print(now(),tag,h,i,flush=True)
        report('GB',tag,ids)
        if additional:
            for h,i in enumerate(ids):
                x,z,L,u,lag=gb_load(t,i,tc)
                c=k.cells_at(x,L,4);G=average_graph(x,L,nn=6)
                match_single('GB',tag,i,x,z,L,u,lag,c,G,stress=t=='23')
                if h%100==0:print(now(),tag,'wave',h,i,flush=True)
            report_waves('GB',tag,ids)
if __name__=='__main__':
    for group in sys.argv[1:]:
        if group=='HS':hard_pilot()
        else:
            t,split=group.split('-')
            bench(t,split,split=='test')
