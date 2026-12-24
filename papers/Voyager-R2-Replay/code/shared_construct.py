"""Exploratory design of an exact shared-budget obstruction. Compare equal reference spectra vs joint forecasts."""
from shared_edge_dev import *
from scipy.linalg import null_space
from scipy.optimize import root
def make(xi=(1.,1.),t=.02,s=(1.,1.5),rel=0.48):
    n=6;eye=np.eye(6);i,j=pairs(n)
    w=np.array([.8,1.,1.,.15,2.,1.,1.,.15,2.,1.,.15,2.,.15,2.,.5])
    v=np.array([[.5,.5,-.5,-.5,0,0],[0.,0,1/np.sqrt(2),-1/np.sqrt(2),0,0]]).T
    u=np.array([[1,1,1,1,-4,0],[1.,1,1,1,1,-5]]).T/np.sqrt([20.,30.])
    update=np.array([(np.outer(a,b)+np.outer(b,a))[i,j] for a in v.T for b in u.T])
    b=np.array([0,1,0,0,2,2])
    Z=position(b[None])
    def vals(w):return inputs(n,w,Z,s)
    def a(x):return np.array([a0.ravel() for a0,K in vals(w+x@update)]).ravel()
    K,K2=[k for _,k in vals(w)]
    g=4.8
    outer=(1-g*K2[0,0])/(1-g*K[0,0])
    inner=(1-g/2*(K2[0,0]-K2[1,0]))/(1-g/2*(K[0,0]+K[1,0]))
    if inner<=outer:return
    m=np.sqrt(outer+(inner-outer)*rel)
    design=t*np.array([1,1,m,-m])
    x=root(lambda x:a(x)-design,np.zeros(4)).x
    ww=w+x@update
    return ww,b,s,outer,inner
def find():
    best=0
    for ss in [(1.,1.5),(1.,1.25),(.5,1.),(.25,.75),(2.,2.5),(1.,2.),(.1,.5)]:
        for t in np.geomspace(.000015,.03,60):
            args=make(t=t,s=ss)
            if args is None:continue
            w,b,s,outer,inner=args
            if w.min()<0 or w[incidence(6,F).sum(1)==1].min()<w[0]:continue
            val=calc(6,w,position(b[None]),s)
            if not val or val['best']<=best:continue
            best=val['best']
            print(t,val['best'],val['ss'],np.round(w,5),outer,inner)
            val['bins']='010022'
            Path('results/shared_construct.json').write_text(json.dumps(val,indent=2)+'\n')
    if best>0:
        ex=json.load(open('results/shared_construct.json'))
        for dig in (1,2,3,4,5,6):
            ww=np.round(ex['w'],dig)
            val=calc(6,ww,position(b[None]),ex['ss'])
            if val:print('rounding',dig,val);break
if __name__=='__main__':find()
