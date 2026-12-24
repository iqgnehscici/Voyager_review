"""Cost and rough descriptor accuracy on two designated .55 development starts only."""
from graph import cage_features
from release import collect,now
import numpy as np,time
from pilot import csvout
def run():
    rows=[]
    for i in range(2):
        x,z,L,u,t=collect(.55,'dev',i,24)
        target=np.linalg.norm(u,axis=-1).mean(0)
        for steps in [1500,15000,150000]:
            start=time.perf_counter()
            m,v,a=cage_features(x,z,L,steps)
            elapsed=time.perf_counter()-start
            for q in [0,1]:
                y=np.c_[np.linalg.norm(m,axis=1),np.sqrt(v),a,target][z==q]
                r=np.corrcoef(y.T)
                joint=np.sqrt(max(0.,r[-1,:3]@np.linalg.solve(r[:3,:3],r[-1,:3])))
                rows.append(dict(start=i,species=q,steps=steps,elapsed=elapsed,center=r[0,-1],fluctuation=r[1,-1],accept=r[2,-1],within_sample=joint))
                print(now(),i,steps,'sec',round(elapsed,2),'species',q,'r',r[:3,-1].round(3),'3-var within-sample',round(joint,4),flush=True)
    csvout('results/HS55/pilot/cage-iterations.csv',rows)
if __name__=='__main__':run()
