"""T22 follow-up. Rational certificate for *all* nonzero invisible eigenvalues.
Works after the crossing kernels are built. Floating estimates are not inputs.
"""
import math
import json
from collections import defaultdict, Counter
from itertools import product
from pathlib import Path
from fractions import Fraction
from sympy import Matrix, Rational, zeros, factor_list, Symbol
from restore_exact import rows, lawkernel

def orbit(t,n):
    return tuple(sorted(rows(t,n)))

def count_binary(table):
    # Generating function in the six margins of a binary coloring.
    # For output-exchangeable signed masses we sum over all output
    # permutations of the requested margins. Complement at half size.
    n=sum(table[0])
    z={(0,)*6:1}
    for i,row in enumerate(table):
        for j,x in enumerate(row):
            if not x:
                continue
            d=defaultdict(int)
            for st,w in z.items():
                for v in range(min(x,3*n//2-sum(st[:3]))+1):
                    t=list(st);t[i]+=v;t[3+j]+=v
                    d[tuple(t)]+=w*math.comb(x,v)
            z=d
    acc=Counter()
    for k,val in z.items():
        acc[tuple(sorted(k[:3]))+k[3:]]+=val
    return acc

def run(n):
    reps={}
    for t in product(range(n+1), repeat=4):
        o=orbit(t,n)
        if min(map(min,o))>=0:
            reps[o]=t
    obs=sorted(reps)
    where={o:i for i,o in enumerate(obs)}
    k=len(obs)
    inc=defaultdict(lambda:[0]*k)
    S=zeros(k,k)
    for i,o in enumerate(obs):
        for j,y in count_binary(o).items():
            inc[j][i]=y
        for u,a in lawkernel(reps[o],n,((n//3,)*3,)*3).items():
            S[i,where[orbit(u,n)]]+=a
    C=Matrix(list(inc.values()))
    # DomainMatrix rational reduction avoids tolerances.
    basis=Matrix.hstack(*C.nullspace())
    assert (C*basis).is_zero_matrix
    r=basis.cols
    piv=list(basis.T.rref()[1])
    adj=S.T*basis
    L=basis[piv,:].inv()*adj[piv,:]
    assert basis*L==adj
    prob=L/math.factorial(n)**3
    x=Symbol('x')
    factors=factor_list(prob.charpoly(x).as_expr(),x)[1]
    ell=Rational(2,9*(n-1)**2)
    assert prob.charpoly(x).as_expr().subs(x,ell)==0
    return dict(n=n,row_orbits=k,compressed_invisible=r,
                factors=[[str(f),int(m)] for f,m in factors],
                exact_intertwining=True)
if __name__=='__main__':
    answer=[run(n) for n in (3,6)]
    print(answer)
    Path('results/flow/spectrum_check.json').write_text(json.dumps(answer,indent=2)+'\n')

