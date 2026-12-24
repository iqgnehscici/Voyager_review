"""T40b list, two-clock hypotheses up/down and fixed controls."""
import math,hashlib,os
from pathlib import Path
from photo_core import ROOT
import csv,json
OUT=ROOT/'results'/'cubic'
OUT.mkdir(exist_ok=True,parents=True)
def dump(name,v):
    (OUT/(name+'.json')).write_text(json.dumps(v,indent=2,default=lambda x:x.item(),allow_nan=False)+'\n')
def save(name,rows):
    rows=list(rows)
    with (OUT/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,dict.fromkeys(k for row in rows for k in row))
        w.writeheader();w.writerows(rows)
def seed(k,b):
    return int.from_bytes(hashlib.blake2b(f'622790,{k},{b}'.encode('ascii'),digest_size=8).digest(),'big')
def ledger():
    v=[]
    def add(kind,l,label,x,z,N,U=(0.,1.)):
        for u in U:
            v.append(dict(id=len(v),kind=kind,l=l,n=l*l//3,lever=label,x=x,z=z,u=u,trials=N))
    for l in [6,12]:
        for x in [.03,.1,.2]:add('cal',l,str(x),x,'',262144,(0.,.5,1.))
    for l in [12,24,48,96,192,384]:
        n=l*l//3
        for p in [1.,.75]:add('scan',l,'n^-'+str(p),n**(-p),'',65536)
        for z in [.25,.5,1.,2.]:add('scan',l,'z'+str(z),z/math.sqrt(n),z,65536)
        if l<=96:
            add('scan',l,'n^-0.25',n**(-.25),'',65536)
            add('scan',l,'fixed',.1,'',65536)
    for l in [96,384]:
        for z in [.5,1.]:add('repeat',l,'z'+str(z),z/math.sqrt(l*l//3),z,262144)
    l=768;z=.5
    add('primary',l,'z0.5',z/math.sqrt(l*l//3),z,8388608)
    return v
if __name__=='__main__':
    v=ledger();save('cases',v)
    with (OUT/'paths.in').open('w') as f:
        print(len(v),file=f)
        for h in v:
            print(*(h[k] for k in ['id','l','x','u','trials']),file=f)
            for b in range(32):print(seed(h['id'],b),file=f)
    print(len(v),sum(h['trials'] for h in v),'expected turns',sum(h['trials']*2*h['n']*h['x'] for h in v))
