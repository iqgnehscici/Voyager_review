"""Prespecified T39c–d simulation ledger and independent streams."""
from photo_core import *
import hashlib
def seed(i,b,s=''):
    return int.from_bytes(hashlib.blake2b(f'622590,{i},{b}{s}'.encode('ascii'),digest_size=8).digest(),'big')
def grid():
    rows=[]
    def add(part,lever,host,n,x,theta,N=4096,z='',L=0):
        assert N%32==0 and 0<=theta<=1 and x>0
        a=dict(id=len(rows),part=part,lever=lever,host=host,n=n,l=L,x=x,theta=theta,z=z,N=N)
        rows.append(a)
    for l in (12,24,48,96,192,384,768):
        n=l*l//3
        for lab,x,cap in (('1/n',1/n,768),('2/3',n**(-2/3),768),('1/2',n**(-1/2),768),('1/3',n**(-1/3),192),('fixed',.12,96)):
            if l>cap:continue
            for t in (0.,1.):add('c',lab,'torus',n,x,t,L=l)
    for n in (96,384,1536,6144):
        for h in ('triple','shuffle','pair','idle','palindrome','directed'):
            add('checks','2/3',h,n,n**(-2/3),1.)
    for l in (24,96,384,768):
        n=l*l//3
        for z in (.5,1.):
            t=4*z/(3*math.sqrt(n))
            for case,h,b in [('A','torus',0),('B','up',0),('C','triple',t),('D','torus',t)]:
                add('d',case,h,n,z/math.sqrt(n),b,32768,z,l)
    for l in (36,96,384):
        n=l*l//3
        for i,z in enumerate((.6,.6/math.sqrt(2),0)):
            x=z/math.sqrt(n) if z>0 else 1.44/(3*n)
            add('triad',i,'torus',n,x,(0,.72/(3*n*x),1.)[i],8192,z,l)
    for l in (12,24):
        for h in ('torus','shuffle'):add('stress',h,h,l*l//3,.5,1.,65536,L=l)
    for n in (384,24576):add('asymm','shared','share',n,1/math.sqrt(n),0.,32768)
    l=3072;n=l*l//3
    add('late','1/2','torus',n,n**(-1/2),0.,4096,1.,l)
    return rows
if __name__=='__main__':
    t=grid();save('grid',t)
    with (OUT/'paths.in').open('w') as f:
        print(len(t),file=f)
        for a in t:
            print(*(a[k] for k in ['id','host','n','l','x','theta','N']),file=f)
            for b in range(32):print(seed(a['id'],b),file=f)
    print(len(t),sum(k['N'] for k in t))
