"""Development only. Unweighted graph atlas and selected weighted examples.
Identify simple candidates by their tracer coefficients before full-generator checks.
"""
from discovery import *
import networkx as nx
from collections import Counter
@lru_cache(None)
def geometry(n):
    f=list(it.combinations(range(n),3))
    w,L,U,C,F=lifts(n,f)
    Z,parts=hardprofiles(n,w)
    return f,L,U,F,Z,parts
def scan():
    # grid of frequencies times 2^(1/3), indicative only
    ss=2.**(np.arange(-18,23)/3)
    state={}; stats={}
    for n in range(4,8):
        start=time.perf_counter()
        faces,L,U,F,Z,parts=geometry(n)
        count=Counter();mx={}
        for no,gr in enumerate(nx.graph_atlas_g()):
            if len(gr)!=n or not nx.is_connected(gr):continue
            w=nx.to_numpy_array(gr,nodelist=range(n))[tuple(pairs(n))]
            m=F@w>=3
            if not np.any(m):continue
            count['graphs_with_face']+=1;count['faces']+=int(m.sum())
            A=w@L.reshape(len(w),-1)
            lam,O=np.linalg.eigh(A.reshape(L.shape[1:]))
            ia=np.flatnonzero(m)
            frows=U[m]@O
            coeff=(Z@O)[None,:,:]*frows[:,None,:]
            vals=coeff@(1/(ss[None,:]+lam[:,None]))
            sgn=np.sign(vals)
            sgn[np.abs(vals)<1e-12]=0
            root=(sgn.min(-1)<0)&(sgn.max(-1)>0)
            count['masks']+=root.size;count['root_on_grid']+=int(root.sum())
            den=1-6*((frows*frows)@(1/(ss[None,:]+lam[:,None])))
            Q=6*vals**2/den[:,None,:]
            # indicator of nonempty upward excursion
            count['rising']+=int((np.diff(Q)>1.e-12).any(-1).sum())
            if not np.any(root):continue
            aa,bb=np.nonzero(root)
            val=vals[aa,bb];q=Q[aa,bb];vc=coeff[aa,bb];dd=den[aa]
            for k in (1,3,6,9,12):
                s1=ss[:-k];s2=ss[k:];s0=s1*s2/(s1+s2)
                q0=6*(vc@(1/(s0[None,:]+lam[:,None])))**2/(1-6*((frows[aa]**2)@(1/(s0[None,:]+lam[:,None]))))
                x1=s0*q0
                x2=s1*s2/(s2-s1)*(q[:,:-k]-q[:,k:])
                robust=s2*val[:,:-k]**2<s1*val[:,k:]**2
                for name,sc in [('both',np.minimum(x1,-x2)),('neg',-x2)]:
                    sc=np.where(robust,sc,0)
                    y,l=np.unravel_index(sc.argmax(),sc.shape);score=sc[y,l]
                    if score<=mx.get(name,0):continue
                    mx[name]=score
                    a,b=aa[y],bb[y]
                    f=faces[ia[a]]
                    state[f'{n}_{name}']=dict(score=float(score),n=n,graph_index=no,w=w.tolist(),face=list(f),bins=parts[b],a=val[y,:].tolist(),s=[float(z[l]) for z in [s0,s1,s2]],x=[float(x1[y,l]),float(x2[y,l])])
        print(n,dict(count),mx,time.perf_counter()-start,flush=True);stats[str(n)]=dict(count)
        Path('results/dev_clocks.json').write_text(json.dumps(dict(best=state,stats=stats),indent=2)+'\n')
if __name__=='__main__':scan()
