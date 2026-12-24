"""For n=8192, t=.1 and M=3 verify rational inequalities, independently of FFT."""
from fractions import Fraction as Q
from math import factorial,comb
from pathlib import Path
import json
n=8192
t=Q(1,10)
terms=14
# Conditional return through 14 jumps (no wrap) and upper bound all remaining paths.
p=sum(comb(j,j//2)*t**j/factorial(j) for j in range(0,terms+1,2))
z=sum((-2*t)**j/factorial(j) for j in range(terms+1))
zlo=z- (2*t)**(terms+1)/factorial(terms+1)
tail=(2*t)**(terms+1)/factorial(terms+1)/(1-2*t/(terms+2))
lo,hi=Q(82693,10**5),Q(82694,10**5)
assert lo<zlo*p and z*p+tail<hi
dlo=lo;dhi=hi
O=1+Q(7,8)*(1-lo)/(lo*(1-Q(7,8)*hi))
assert O<Q(167,100)
b=list(map(lambda x:Q(x,16),[10,11,13,14]))
def v(x):
    return x*hi*(1-x*lo)+x*x*(1-lo)
def root(x,upper):
    from math import isqrt
    return Q(isqrt(x.numerator*10**18//x.denominator)+int(upper),10**9)
num=sum(max(0,root(Q(n),False)*lo*(y-x)-root(2*(v(x)+v(y)),True))**2 for x,y in zip(b,b[1:]))
den=2*3**2*4*(3*hi/4)*(1-3*lo/4)
X=num/den
assert X>Q(543,100)
r=dict(n=n,M=3,t=str(t),diagonal=[str(lo),str(hi)],upper_O=str(O),lower_X=str(X),approx=[float(O),float(X)])
print(r)
Path('checks/connected.json').write_text(json.dumps(r,indent=2)+'\n')

