"""Parse P. Robustelli's open archived MD simulation. Input and decision rule: protocol/01_rest2.md."""
from pathlib import Path
import hashlib,json,re
import numpy as np
PATH=Path('data/prod.log')
def parse(path=PATH):
    hdr=re.compile(rb'^Replica exchange at step +(\d+) time +([0-9.]+)')
    pat=re.compile(rb'^Repl ex\s+0'+b''.join(rb'([ x]+)'+str(j).encode() for j in range(1,10))+rb'\s*$')
    steps=[]; actions=[]; times=[];dups=0;h=hashlib.md5();sha=hashlib.sha256()
    with open(path,'rb') as stream:
        current=None
        for b in stream:
            h.update(b);sha.update(b)
            if b.startswith(b'Replica exchange at step'):
                m=hdr.match(b)
                assert current is None and m,b
                current=(int(m[1]),float(m[2]))
            if b.startswith(b'Repl ex'):
                m=pat.match(b)
                assert current and m,b
                act=[b'x' in v for v in m.groups()]
                if steps and current[0]==steps[-1]:
                    assert actions[-1]==act and times[-1]==current[1]
                    dups+=1
                else:
                    steps.append(current[0]);times.append(current[1]);actions.append(act)
                current=None
    assert current is None and h.hexdigest()=='994e289fc45967bacfe163b529f990ed'
    steps=np.array(steps);times=np.array(times);a=np.array(actions,dtype=np.int8)
    # The physical time is printed to five decimals from single-precision values.
    assert np.all(np.diff(steps)==800)
    assert np.allclose(times,(steps*.002).astype(np.float32).astype(float),rtol=0,atol=5.1e-6)
    i,j=np.nonzero(a);offset=int((j[0]-i[0])%2)
    assert np.all((j-i)%2==offset)
    target=np.array([96703,99345,101671,103693,106298,108962,111368,114136,116203])
    assert np.array_equal(a.sum(0),target) and len(a)==624999
    np.savez_compressed('data/rest2.npz',a=a,offset=offset)
    report=dict(source="https://doi.org/10.5281/zenodo.14799045",sha256=sha.hexdigest(),md5=h.hexdigest(),
                n=len(a),empty=int((a.sum(1)==0).sum()),first=int(steps[0]),last=int(steps[-1]),
                interval=800,dt_ps=1.6,duplicates=dups,offset=offset,counts=a.sum(0).tolist(),footer_agrees=True)
    Path('checks/rest2_parse.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
if __name__=='__main__':parse()
