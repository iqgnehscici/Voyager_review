"""Supplementary fixed-roster upper limit. Negative group tests should include a sensitivity bound."""
import sys,math
from pathlib import Path
import numpy as np
from decisions import indexed,data_panel,ci
from pilot import write_json
import k3_tools as k
def upper(panels,l=24,alpha=.01):
    W,D=(np.stack([v[q] for v in panels])for q in ('W','D'))
    B=max(v['B_D']for v in panels)
    M=max(v['M'] for v in panels)
    assert np.all(W<=M*D+1.e-8) and np.max(D)<=B+1.e-8
    # Work with candidates strictly below the deterministic ceiling M.
    idx=k.match_indices(len(panels),l)
    def loge(u):return k.log_evalue(((M*D-W)/(M-u)-D)/B,idx)
    a,b=0.,M
    for _ in range(46):
        c=.5*(a+b)
        if loge(c)>=-math.log(alpha):b=c
        else:a=c
    x=np.stack([W.mean(1),D.mean(1)],1)
    j=ci(x,[1,-1],alpha)
    return dict(estimate=W.sum()/D.sum(),M=M,B=B,alpha=alpha,upper_conditional=b,paired_start_limits=j)
if __name__=='__main__':
    for path in sys.argv[1:]:
        out=Path(path)
        rec,files=indexed(out)
        ans={v:upper(data_panel(rec,files,v),alpha=.05 if out.name=='pilot' else .01) for v in ['group','raw']}
        write_json(out/'upper.json',ans)
        print(out,[(v,round(q['estimate'],4),round(q['upper_conditional'],4))for v,q in ans.items()])
