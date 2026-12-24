"""Direct offline audit of the fixed-lag dust comparisons in Fig. 3b.
Use Python 3.11+ with no third-party libraries. No import from the production code.

First run: python3 reproduce/inputs.py --fetch --group plasma
Then:      python3 reproduce/dust.py > fixed_lags.csv

The six series, eligibility criteria and lags are those of the original analysis.
All values are computed before the optional comparison with saved output.
"""
from __future__ import annotations
from collections import defaultdict
from cmath import phase, rect
from pathlib import Path
from hashlib import sha256
from itertools import combinations
from math import fsum, isfinite, tau, lcm, floor, sqrt
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import argparse, csv, sys

ROOT=Path(__file__).resolve().parents[1]
SERIES=(('A',9,9,362),('B',18,9,1424),('C',27,9,1001),
        ('D',36,10,1336),('E',46,10,1129),('F',56,10,967))
CELLS={7:('0012121','0001122'),8:('00012121','00011122')}
LAGS=(15,30,60,120)
NS='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'


def read_book(name,root):
    """Only accept the stated input bytes, then read numeric worksheet cells."""
    with (ROOT/'reproduce/inputs.csv').open() as f:
        spec,=[r for r in csv.DictReader(f) if r['path']=='data/plasma/'+name]
    path=root/spec['path']
    if not path.is_file():
        raise SystemExit("Retrieve the two plasma inputs first. See the file header.")
    if sha256(path.read_bytes()).hexdigest()!=spec['sha256']:
        raise ValueError("Unexpected input digest for "+name)
    cells={}
    with ZipFile(path) as z:
        with z.open('xl/worksheets/sheet1.xml') as sheet:
            for _,x in ET.iterparse(sheet,events=('end',)):
                if x.tag!=NS+'c':
                    continue
                key=x.get('r')
                if x.get('t','n')=='n' and x.find(NS+'v') is not None:
                    col=0
                    for letter in key:
                        if letter.isdigit():
                            break
                        col=26*col+ord(letter)-64
                    t=int(key.lstrip('ABCDEFGHIJKLMNOPQRSTUVWXYZ'))-2
                    v=float(x.findtext(NS+'v'))
                    if t>=0:
                        if not isfinite(v):
                            raise ValueError("Nonfinite coordinate")
                        cells[t,col-1]=v
                x.clear()
    return cells


def lift(z,divisor=1):
    """Continuous lift with first value zero, using consecutive quotients."""
    a=[0.]
    for x,y in zip(z,z[1:]):
        a.append(a[-1]+phase(y/x)/divisor)
    return a


def average(z):
    return complex(fsum(a.real for a in z),fsum(a.imag for a in z))/len(z)


def decompose(frames):
    n=len(frames[0])
    m=n-2
    order=lcm(2,m)
    ok_steps=True
    for t,now in enumerate(frames):
        for i,z in enumerate(now):
            spacing=min(abs(z-y) for j,y in enumerate(now) if j!=i)
            if spacing==0 or (t+1<len(frames) and abs(frames[t+1][i]-z)>=.3*spacing):
                ok_steps=False
    rows=[]
    for now in frames:
        c=average(now)
        rows.append([v-c for v in now])
    shell=[]
    in_band=0
    g,h=[],[]
    for z in rows:
        seq=sorted(range(n),key=lambda j:(abs(z[j]),phase(z[j]),j))
        shell.append(seq)
        inner,outer=seq[:2],seq[2:]
        g.append(average([(z[j]/abs(z[j]))**2 for j in inner]))
        h.append(average([(z[j]/abs(z[j]))**m for j in outer]))
        in_band+=int(abs(z[inner[1]])<.7*abs(z[outer[0]]) and abs(g[-1])>.7 and abs(h[-1])>.5)
    omega=lift(h,m)
    inner=lift(g,2)
    drift=[a-b for a,b in zip(omega,inner)]
    phase_ok=all(abs(y-x)*order<.75*(tau/2) for x,y in zip(drift,drift[1:]))
    eligible=ok_steps and in_band>=.9*len(rows) and phase_ok
    # Fixed particle identities define the observed dimer direction.
    i,j=shell[0][:2]
    axis=lift([(z[i]-z[j])**2 for z in rows],2)
    angles=[[phase(z[q]) for q in shell[0][2:]] for z in rows]
    def relative(a):
        return [tuple((v-s)%tau for v in t) for t,s in zip(angles,a)]
    # Anonymous geometry is reconstructed anew at each frame.
    current=lift([(z[idx[0]]-z[idx[1]])**2 for idx,z in zip(shell,rows)],2)
    advance=lift([a*rect(1.,-m*u) for a,u in zip(h,current)],tau)
    return int(eligible),[relative(axis),relative(omega),relative([0.]*len(rows))],advance


def tracked(theta,lag):
    m=len(theta[0])
    out=defaultdict(float)
    for a,b in zip(theta,theta[lag:]):
        # Uniform common ray. Re-sort endpoint labels inside every interval.
        # The rank permutation is constant there, so one midpoint suffices.
        boundary=sorted({0.,tau,*a,*b})
        for left,right in zip(boundary,boundary[1:]):
            ray=(left+right)*.5
            src=sorted(range(m),key=lambda k:(a[k]-ray)%tau)
            dst=sorted(range(m),key=lambda k:(b[k]-ray)%tau)
            mapping=tuple(dst.index(k) for k in src)
            out[mapping]+=(right-left)/tau
    return {perm:weight/(len(theta)-lag) for perm,weight in out.items()}


def predicted(adv,lag,m):
    law=defaultdict(float)
    for a,b in zip(adv,adv[lag:]):
        shift=b-a
        lo=floor(shift)
        for k,weight in [(lo,lo+1-shift),(lo+1,shift-lo)]:
            p=tuple((j+k)%m for j in range(m))
            law[p]+=weight
    return {p:s/(len(adv)-lag) for p,s in law.items()}


def covariance(law,word):
    # Sum the three normalized principal 2 x 2 minors on the observed cells.
    # This uses the complete 3 x 3 transfer table, without the cyclic shortcut.
    if abs(fsum(law.values())-1)>1.e-11:
        raise ValueError('Unnormalized ray weights')
    size=[word.count(i) for i in '012']
    def e2(a):
        return fsum(a[3*i+i]*a[3*j+j]-a[3*i+j]*a[3*j+i] for i,j in combinations(range(3),2))
    terms=[]
    for p,weight in law.items():
        a=[0]*9
        for i,j in enumerate(p):
            a[3*int(word[i])+int(word[j])]+=1
        terms.append((weight,[x/sqrt(size[i//3]*size[i%3]) for i,x in enumerate(a)]))
    mean=[fsum(w*z[i] for w,z in terms) for i in range(9)]
    return fsum(w*e2(z) for w,z in terms)-e2(mean)


def run(root):
    xx=read_book("data1.xlsx",root)
    yy=read_book("data2.xlsx",root)
    for name,start,n,nframes in SERIES:
        m=n-2
        frames=[[complex(xx[t,j],yy[t,j]) for j in range(start,start+n)] for t in range(nframes)]
        assert not all((nframes,j) in xx and (nframes,j) in yy for j in range(start,start+n))
        eligible,angles,advance=decompose(frames)
        for lag in LAGS:
            row=dict(group=name,h=lag,eligible=eligible,origins=nframes-lag)
            for prefix,values in zip(('','outer_','lab_'),angles):
                law=tracked(values,lag)
                for label,word in zip('PQ',CELLS[m]):
                    row[prefix+label]=covariance(law,word)
            model=predicted(advance,lag,m)
            for label,word in zip('PQ',CELLS[m]):
                row[label+'_hat']=covariance(model,word)
            row['over_outer']=int(-row['P']>=.005+abs(row['outer_P']) and row['Q']>=.005+abs(row['outer_Q']))
            yield row


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=ROOT,help="directory with data/plasma")
    parser.add_argument('--compare',type=Path,help="optional slot_planned.csv from production calculation")
    a=parser.parse_args()
    rows=list(run(a.root))
    out=csv.DictWriter(sys.stdout,fieldnames=list(rows[0]))
    out.writeheader()
    out.writerows(rows)
    used=[r for r in rows if r['eligible']]
    signed=[r['group']+str(r['h']) for r in used if r['over_outer']]
    err=max(abs(r[c]-r[c+'_hat']) for r in used for c in 'PQ')
    print('Eligible records',sorted(set(r['group'] for r in used)),'flagged lags',signed,
          'largest eligible geometry error',f'{err:.10g}',file=sys.stderr)
    if a.compare is not None:
        with a.compare.open() as f:
            tab=list(csv.DictReader(f))
        assert len(tab)==len(rows)==24
        delta=[]
        for x in rows:
            ref,=[r for r in tab if r['group']==x['group'] and int(r['h'])==x['h']]
            for k,v in x.items():
                if type(v) is float:
                    delta.append(abs(float(ref[k])-v))
                elif str(ref[k])!=str(v):
                    raise ValueError((x['group'],x['h'],k,ref[k],v))
        print('Compared fields',len(delta),'max discrepancy',f'{max(delta):.10g}',file=sys.stderr)
        assert len(delta)==192 and max(delta)<1e-10


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    main()
