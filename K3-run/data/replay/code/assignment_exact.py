"""A4 independent check. Exact Taylor jets of the L-shaped two-spring example.
No sampled molecular input. Fixed finite degree, rational arithmetic.
"""
import json
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
def cauchy(a,b,l):
    return sum(a[i]*b[l-i] for i in range(l+1))
def jet(pi,w,k):
    x=[[[Q(a),Q(b)] for a,b in zip(q,v)] for q,v in
        zip([(1,0),(1,1),(5,5),(0,0)],[w[j] for j in pi]+[(0,0)])]
    for m in range(5):
        f=[[Q(0),Q(0)] for i in range(4)]
        for i,j in [(3,0),(0,1)]:
            r=[[x[i][d][h]-x[j][d][h] for h in range(m+1)] for d in range(2)]
            rs=[sum(cauchy(a,a,h) for a in r) for h in range(m+1)]
            assert rs[0]==1
            # b=1/sqrt(rs) from b*b*rs = 1
            b=[Q(1)]
            for h in range(1,m+1):
                b.append(Q(0))
                b[h]=-sum(rs[h-l]*cauchy(b,b,l) for l in range(h+1))/2
            for d in range(2):
                v=k*(cauchy(r[d],b,m)-r[d][m])
                f[i][d]+=v;f[j][d]-=v
        for i in range(4):
            for d in range(2):x[i][d].append(f[i][d]/((m+2)*(m+1)))
    return x[3]
def main():
    output=[]
    for w in [[(1,0),(0,1),(0,0)],[(-2,3),(4,0),(1,1)],[(4,-3),(1,0),(3,-2)]]:
        for k in [Q(1),Q(4,3)]:
            s=[[Q(0)]*7 for _ in range(2)]
            for p in permutations(range(3)):
                x=jet(p,w,k)
                sign=1 if (p[1]-p[0])%3==1 else -1
                for d in range(2):
                    for m in range(7):s[d][m]+=sign*x[d][m]/6
            (a,b),(c,d),(e,g)=w
            det=(a-e)*(d-g)-(b-g)*(c-e)
            assert all(not v for row in s for v in row[:6])
            assert s[1][6]==k*k*det/1080
            output.append(dict(w=w,k=str(k),oriented_area=det,Y6=str(s[1][6])))
    pp=Path('checks/assignment_exact.json')
    pp.write_text(json.dumps(output,indent=1)+'\n')
    print('Verified',len(output),'exact signs, zeros and amplitudes')
if __name__=='__main__': main()

