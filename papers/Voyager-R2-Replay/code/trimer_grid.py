"""Prospective input T41. Ordered parameter list and all seed values."""
from trimer_exact import *
def settings():
    a=set()
    for u,t in product((-1,-.5,0,.5,1),(0,.5,.9,1)):a.add((768,1,t,u))
    for l,j,u in product((48,192,768),range(4),(-1,0,1)):a.add((l,j,0,u))
    assert len(a)==53
    for i,(l,j,t,u) in enumerate(sorted(a)):
        n=l*l//3
        x=[n**(-2/3),.388/math.sqrt(n),.582/math.sqrt(n),2/math.sqrt(n)][j]
        yield dict(id=i,l=l,n=n,time=j,x=x,m=n*x,theta=t,u=u,N=65536 if l==768 and j==1 else 16384)
def write():
    g=np.random.default_rng(621411)
    s=list(settings())
    lines=[str(len(s))]
    seeds=set()
    for r in s:
        v=g.bit_generator.random_raw(64)
        seeds.update(v.tolist())
        lines+=[' '.join(str(r[k]) for k in ("id","l","x","theta","u","N")), ' '.join(map(str,v))]
    assert len(seeds)==len(s)*64
    table('cases',s)
    (OUT/'paths.in').write_text('\n'.join(lines)+'\n')
    print(len(s),sum(x['N'] for x in s),len(seeds))
if __name__=='__main__':write()
