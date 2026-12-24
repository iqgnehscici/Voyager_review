"""Full pipeline sanity check on artificial velocities. No MD results."""
from assess import *
from release import setup
from graph import cached
import copula
def mock(tag,role,i):
    _,x,z,L=setup(.55,'dev',i)
    noise=rng('synthetic',i)
    v=noise.normal(size=(12,len(z),3))*(.1+.15*z[:,None])
    return x,z,L,v,1.
if __name__=='__main__':
    import assess
    device=init_device()
    path=Path('models/smoke')
    net=restore(path/'seed0.pt',device)
    copula.load_data=mock;assess.load_data=mock
    fit=optimize([('dev',i)for i in range(4)],[('dev',4)],net,'synthetic',True,path/'within')
    info=dict(tag='synthetic',sha256=digest(path/'seed0.pt'),auxiliary=True)
    root=Path('results/smoke-centered');root.mkdir(exist_ok=True)
    start=time.perf_counter()
    for i in range(5):
        experiment_panel(info,net,fit,'dev',i,root,transfer=True,draws=256,kin=True)
        print(i,round(time.perf_counter()-start,1),flush=True)
    f=np.load(root/'dev-0000.npz')
    print('arrays',len(f.files),flush=True)
    for label in ('MD','P','S','L','E2','E4'):
        print('synthetic',label,f[label+'_raw_W'].mean(),f[label+'_raw_D'].mean(),flush=True)
