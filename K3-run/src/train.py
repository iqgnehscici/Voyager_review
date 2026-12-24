"""Fit conditional displacement densities from training structures only."""
from flow import *
from graph import cached
from release import collect
from prepare import now,asjson,digest
from hard import seed,rng
from pathlib import Path
import sys,json,time,argparse,copy

def load_data(tag,role,i):
    if tag.startswith('HS'):
        return collect(int(tag[2:])/100.,role,i,12 if role in ['dev','train'] else 24)
    if tag.startswith('GB'):
        from external import gb_load
        t=tag[2:]; tc=40 if t=='23' else 5
        f=Path(f'data/GB/{t}/{i:04}_{tc:02}.npz')
        with np.load(f) as a:assert str(a['split'])==role
        return gb_load(t,i,tc)
    raise KeyError(tag)
def roster(tag,role,end=None):
    if tag.startswith('HS'):
        total=end if end is not None else (64 if role=='train' else 16)
        if role=='train':return [('dev' if i<12 else 'train',i)for i in range(total)]
        if role=='test' and end is None:raise ValueError('explicit test size required')
        return [(role,i)for i in range(total)]
    if tag.startswith('GB'):
        n=300 if tag=='GB23' else 3000
        ids={'train':range(1,int(.4*n)+1),'val':range(int(.4*n)+1,n//2+1),'test':range(n//2+1,n+1)}[role]
        return [(role,i) for i in list(ids)[:end]]
    raise ValueError(tag)
def example(x,z,L,u,device,aux=True):
    a=cached(x,z,L,aux=aux)
    if u is not None:a['u']=np.ascontiguousarray(u.transpose(1,0,2),dtype='f')
    return tensors(a,device)
def init_device():
    torch.set_num_threads(1)
    if torch.cuda.is_available():
        torch.backends.cuda.matmul.allow_tf32=False
        return 'cuda'
    return 'cpu'
def save(path,model):
    tmp=path.with_suffix('.tmp')
    torch.save(dict(config=model.config,state={q:y.detach().cpu() for q,y in model.state_dict().items()}),tmp)
    tmp.replace(path)
def restore(path,device):
    d=torch.load(path,map_location='cpu',weights_only=True)
    model=Model(**d['config'])
    model.load_state_dict(d['state']);model=model.to(device);model.eval()
    return model
@torch.no_grad()
def evaluate(model,valid):
    model.eval()
    vals=[-inverse(model(o),o['u'])[2].mean() for o in valid]
    return float(torch.stack(vals).mean().item())
def learn(training,valid,tag,path,j,epochs=65,patience=12):
    trainkey=seed('flow',tag,j)%2**31
    torch.manual_seed(trainkey)
    data=training[0];dev=data['node'].device
    net=Model(data['node'].shape[1],data['edge'].shape[-1],data['dir'].shape[-1],int(data['types'].max().item()+1)).to(dev)
    net.scales(training)
    optimizer=torch.optim.AdamW(net.parameters(),lr=.0012,weight_decay=.0005)
    lr=torch.optim.lr_scheduler.ReduceLROnPlateau(optimizer,factor=.45,patience=4,threshold=.00005,threshold_mode='abs')
    best=float('inf');last=0;history=[]
    path.mkdir(exist_ok=True,parents=True)
    p=path/f'seed{j}.pt'
    rs=rng('optimization',tag,j)
    total=time.perf_counter()
    for epoch in range(epochs):
        net.train()
        indices=rs.permutation(len(training))
        losses=[]
        for off in range(0,len(indices),2):
            batch=indices[off:off+2]
            optimizer.zero_grad(set_to_none=True)
            for i in batch:
                o=training[i]
                law=net(o)
                _,_,logp=inverse(law,o['u'])
                loss=-logp.mean()
                (loss/len(batch)).backward()
                losses.append(loss.detach())
            torch.nn.utils.clip_grad_norm_(net.parameters(),2.)
            optimizer.step()
        val=evaluate(net,valid);trainloss=float(torch.stack(losses).mean().item())
        if not np.isfinite([val,trainloss]).all():raise ArithmeticError('non-finite flow loss')
        lr.step(val)
        sec=time.perf_counter()-total
        history.append(dict(epoch=epoch,train=trainloss,val=val,lr=optimizer.param_groups[0]['lr'],sec=sec))
        if val<best:
            if best-val>2e-5:last=epoch
            best=val;save(p,net)
        if epoch%3==0 or epoch-last>=patience:
            print(now(),tag,'seed',j,epoch,'loss',round(trainloss,6),round(val,6),'best',round(best,6),'seconds',round(sec,2),flush=True)
        if epoch-last>=patience:break
    loaded=restore(p,dev)
    actual=evaluate(loaded,valid)
    assert np.isclose(actual,best,atol=1.e-5)
    asjson(path/f'seed{j}.json',dict(trainkey=trainkey,best=best,history=history,sha256=digest(p)))
    return best
def experiment(tag,path,train_ids,val_ids,aux=True,epochs=65,seeds=3):
    device=init_device()
    assert not set(train_ids).intersection(val_ids)
    assert all(role!='test' for role,i in train_ids+val_ids)
    print(now(),tag,path,device,len(train_ids),len(val_ids),'auxiliary',aux,flush=True)
    train=[];val=[]
    for output,indices in [(train,train_ids),(val,val_ids)]:
        for j,(role,i) in enumerate(indices):
            x,z,L,u,_=load_data(tag,role,i)
            output.append(example(x,z,L,u,device,aux))
            if j%20==0:print('loaded',role,i,flush=True)
    res=[]
    for s in range(seeds):
        res.append(learn(train,val,tag,path,s,epochs=epochs))
    best=int(np.argmin(res))
    asjson(path/'fit.json',dict(tag=tag,created=now(),seeds=seeds,train=train_ids,val=val_ids,
          auxiliary=aux,loss=res,best=best,sha256=digest(path/f'seed{best}.pt'),device=device,
          torch=str(torch.__version__),numpy=np.__version__,script_sha={q:digest('src/'+q+'.py') for q in ['train','graph','flow']}))
    print(now(),tag,'chosen by validation NLL',best,res,flush=True)
def fitted(path):
    path=Path(path);info=json.loads((path/'fit.json').read_text())
    p=path/('seed%d.pt'%info['best'])
    assert digest(p)==info['sha256']
    return info,restore(p,init_device())
def smoke():
    # Timing and numerical test only. All targets are synthetic, including validation.
    from release import setup
    device=init_device();data=[]
    for i in range(5):
        _,x,z,L=setup(.55,'dev',i)
        y=rng('artificial',i).normal(size=(12,len(z),3))*(.08+z[:,None]*.15)
        data.append(example(x,z,L,y,device,True))
    learn(data[:4],data[4:],'synthetic',Path('models/smoke'),0,epochs=4)
if __name__=='__main__':
    if sys.argv[1]=='smoke':smoke()
    else:
        parser=argparse.ArgumentParser()
        parser.add_argument('tag');parser.add_argument('--dev',action='store_true')
        parser.add_argument('--no-cage',action='store_true');parser.add_argument('--epochs',type=int,default=65)
        parser.add_argument('--seeds',type=int,default=3);parser.add_argument('--name',default='')
        args=parser.parse_args()
        if args.dev:
            ids=roster(args.tag,'train',12)
            train,val=ids[:9],ids[9:]
        else:train,val=roster(args.tag,'train'),roster(args.tag,'val')
        folder=Path('models')/(args.name or (args.tag+('-dev' if args.dev else '')))
        assert not (folder/'fit.json').exists()
        experiment(args.tag,folder,train,val,not args.no_cage,args.epochs,args.seeds)
