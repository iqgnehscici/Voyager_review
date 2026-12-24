"""Conditional radial rational-quadratic spline and learnable equivariant angular transform.
All stochastic sources enter only after deterministic graph inference.
See Durkan et al. (2019), Neural Spline Flows, for the rational-quadratic interpolation."""
import os
os.environ.setdefault('MKL_THREADING_LAYER','SEQUENTIAL')
import numpy as np,math
import torch
from torch import nn
from torch.nn import functional as F

def spline(x,p,inverse=False,bound=4.5):
    # p: [sites, 3*K-1]. x: [sites, draws]. Identity tails.
    bins=(p.shape[-1]+1)//3
    w,h,d=p.split((bins,bins,bins-1),dim=-1)
    def knots(v):
        steps=.04+(2*bound-.04*bins)*torch.softmax(v,dim=-1)
        vals=F.pad(steps.cumsum(-1),(1,0))-bound
        return vals
    X,Y=knots(w),knots(h)
    D=F.pad(.05+F.softplus(d+math.log(math.expm1(.95))),(1,1),value=1.)
    inside=x.abs()<bound
    u=x.clamp(-bound+1e-6,bound-1e-6)
    search=Y if inverse else X
    ids=(u[:,:,None]>=search[:,None,1:-1]).sum(-1)
    def select(a):return a.gather(1,ids)
    x0,y0,d0=map(select,(X,Y,D))
    d1=D.gather(1,ids+1)
    width=X.gather(1,ids+1)-x0;height=Y.gather(1,ids+1)-y0
    slope=height/width
    term=d0+d1-2*slope
    if inverse:
        a=(u-y0)*term+height*(slope-d0)
        b=height*d0-(u-y0)*term
        c=-slope*(u-y0)
        theta=(2*c)/(-b-(b*b-4*a*c).clamp_min(0.).sqrt())
        theta=theta.clamp(0.,1.)
        value=x0+width*theta
    else:
        theta=((u-x0)/width).clamp(0.,1.)
        cross=theta*(1-theta)
        value=y0+height*(slope*theta.square()+d0*cross)/(slope+term*cross)
    cross=theta*(1-theta)
    num=slope.square()*(d1*theta.square()+2*slope*cross+d0*(1-theta).square())
    ld=num.log()-2*(slope+term*cross).log()
    return torch.where(inside,value,x),torch.where(inside,(-ld if inverse else ld),torch.zeros_like(ld))

def unit(v):return v/v.norm(dim=-1,keepdim=True).clamp_min(1.e-12)
def mlp(d,w,k):return nn.Sequential(nn.Linear(d,w),nn.SiLU(),nn.Linear(w,k))
class Model(nn.Module):
    def __init__(self,node_dim,edge_dim,dim,types,width=64,depth=3,bins=10):
        super().__init__()
        self.config=dict(node_dim=node_dim,edge_dim=edge_dim,dim=dim,types=types,width=width,depth=depth,bins=bins)
        self.depth=depth;self.bins=bins;self.dim=dim
        self.register_buffer('mean',torch.zeros(node_dim))
        self.register_buffer('std',torch.ones(node_dim))
        self.register_buffer('rad_mu',torch.zeros(types))
        self.register_buffer('rad_sig',torch.ones(types))
        self.node=mlp(node_dim,width*2,width)
        self.edges=mlp(edge_dim,64,width*depth+2)
        self.project=nn.ModuleList([nn.Linear(width,width,bias=False)for _ in range(depth)])
        self.up=nn.ModuleList([mlp(2*width,2*width,width) for _ in range(depth)])
        self.norm=nn.ModuleList([nn.LayerNorm(width)for _ in range(depth+1)])
        self.read=mlp(width*(depth+1),width*2,3*bins-1+4)
        self.orient=nn.Linear(width,2,bias=False)
        for m in (self.read[-1],self.orient):
            m.weight.data.mul_(.04)
            if m.bias is not None:m.bias.data.zero_()
    @torch.no_grad()
    def scales(self,training):
        feat=torch.cat([o['node'] for o in training])
        self.mean.copy_(feat.mean(0));self.std.copy_(feat.std(0).clamp_min(.001))
        for t in range(len(self.rad_mu)):
            log=torch.cat([o['u'][o['types']==t].norm(dim=-1).clamp_min(1e-8).log().reshape(-1) for o in training])
            self.rad_mu[t]=log.mean();self.rad_sig[t]=log.std().clamp(.35,1.5)
    def forward(self,o):
        h=self.norm[0](self.node(((o['node']-self.mean)/self.std).clamp(-8,8)))
        edges=self.edges(o['edge'])
        adj=o['adj']
        kernels=edges[:,:,:-2].chunk(self.depth,dim=-1)
        reps=[h]
        for q in range(self.depth):
            msg=(self.project[q](h)[adj]*torch.tanh(kernels[q])).sum(1)/math.sqrt(adj.shape[1])
            h=self.norm[q+1](h+self.up[q](torch.cat((h,msg),-1)))
            reps.append(h)
        coef=self.read(torch.cat(reps,-1))
        typ=o['types']
        shift=self.rad_mu[typ,None]+torch.tanh(coef[:,0:1])*1.8
        scale=self.rad_sig[typ,None]*torch.exp(.65*torch.tanh(coef[:,1:2]))
        shape=2.5*torch.sigmoid(coef[:,2:3])
        a=1.6*torch.sigmoid(coef[:,3:4]-.5)
        p=1.25*torch.tanh(coef[:,4:])
        # Local basis components, with weights from invariant features.
        direction=o['dir']
        weights=torch.softmax(edges[:,:,-2:]+self.orient(h)[adj],dim=1)
        m=a*o['shift']+.34*(weights[:,:,0:1]*direction).sum(1)
        cov=direction.transpose(1,2)@(weights[:,:,1:2]*direction)
        A=torch.eye(self.dim,device=h.device,dtype=h.dtype)[None]+shape[:,:,None]*cov
        if self.dim==3:
            det=(A[:,0]*torch.linalg.cross(A[:,1],A[:,2])).sum(-1)
        else:det=A[:,0,0]*A[:,1,1]-A[:,1,0]*A[:,0,1]
        A=A/det[:,None,None].pow(1./self.dim)
        return dict(mu=m,scale=scale,shift=shift,p=p,A=A,frame=o['frame'])
def inverse(law,u):
    # u [site, draw, d], in the laboratory frame.
    A=law['A']
    local=u@law['frame']-law['mu'][:,None,:]
    centered=local@torch.linalg.inv_ex(A)[0]
    r=centered.norm(dim=-1).clamp_min(1.e-10)
    x=(r.log()-law['shift'])/law['scale']
    g,ld=spline(x,law['p'])
    v=unit(centered)@law['frame'].transpose(1,2)
    d=local.shape[-1]
    area=math.log(2)+.5*d*math.log(math.pi)-math.lgamma(d/2)
    logp=-.5*(g.square()+math.log(2*math.pi))+ld-law['scale'].log()-area-d*r.log()
    return g,v,logp
def draw(law,g,v):
    # g [site,draw] standard normal, v [site,draw,d] spherical, independent of g.
    y,_=spline(g,law['p'],True)
    r=(law['shift']+y*law['scale']).exp()
    a=unit(v)@law['frame']
    return ((a@law['A'])*r[:,:,None]+law['mu'][:,None,:])@law['frame'].transpose(1,2)
def tensors(o,device,den=torch.float32):
    return {k:torch.as_tensor(v,device=device,dtype=torch.long if k in ('adj','types') else den) for k,v in o.items()}
def check():
    import graph
    from release import setup
    from hard import rng
    torch.set_num_threads(1);torch.manual_seed(231223)
    for dim in (2,3):
        if dim==3:_,x,z,L=setup(.55,'dev',0)
        else:
            with np.load('../K3-study/training_geometry_T0.30.npz')as f:
                x,z,L=f['initial_positions'],f['types'],float(f['box'])
        geom=graph.cached(x,z,L)
        device='cuda' if torch.cuda.is_available() else 'cpu'
        print(dim,device,flush=True)
        o=tensors(geom,device)
        model=Model(o['node'].shape[1],o['edge'].shape[-1],dim,len(np.unique(z))).to(device)
        u=torch.randn((len(x),12,dim),device=device)*.23
        model.scales([{**o,'u':u}])
        law=model(o)
        g,v,ll=inverse(law,u)
        y=draw(law,g,v)
        err=(y-u).abs().max().item()
        print('reconstruction',err,'logp',ll.mean().item(),flush=True)
        assert err<2.e-4
        (-ll.mean()).backward()
        assert all(torch.isfinite(p.grad).all()for p in model.parameters()if p.grad is not None)
        # Validate the analytic normalized Jacobian via a Gaussian-to-vector radial map.
        p=torch.randn((512,29),dtype=torch.double)*.6
        a=torch.randn((512,16),dtype=torch.double)*2
        a.requires_grad_(True)
        b,db=spline(a,p)
        c,dc=spline(b,p,True)
        jac=torch.autograd.grad(b.sum(),a)[0]
        assert torch.max(abs(jac.log()-db))<1.e-9 and torch.max(abs(c-a))<1.e-9 and torch.max(abs(db+dc))<1.e-9
        print('spline jacobian and inverse PASS')
if __name__=='__main__':check()
