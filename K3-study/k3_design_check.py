"""Can each planned K3 measurement detect what it is meant to detect? Synthetic motion only.
Run 'python k3_design_check.py' (one to two minutes, 6 processes). No MD, no archive outcomes.
Positions are 2,000 relaxed soft spheres at the planned hard-sphere density, not equilibrated ones.
"""
from multiprocessing import Pool
import numpy as np
from scipy.sparse import coo_matrix, diags, identity
from scipy.spatial import cKDTree
import k3_tools as k

N, LAUNCHES, BOX = 2000, 24, 1317.8215**(1/3)
TYPES = (np.arange(N) >= 600).astype(int)


def positions(rng, steps=150):
    x, sig = rng.random((N,3))*BOX, np.where(TYPES == 0, 1., .85)
    for _ in range(steps):
        p = cKDTree(x % BOX, boxsize=BOX).query_pairs(1., output_type='ndarray')
        d = x[p[:,0]]-x[p[:,1]]
        d -= BOX*np.rint(d/BOX)
        r, s = np.linalg.norm(d, axis=1), sig[p].mean(axis=1)
        m = r < s
        f = .3*((s-r)/r)[m,None]*d[m]
        np.add.at(x, p[m,0], f)
        np.add.at(x, p[m,1], -f)
    return x % BOX


class Motion:
    def __init__(self, x, rng):
        self.x, self.rng = x, rng
        tree = cKDTree(x, boxsize=BOX)
        self.pairs = tree.sparse_distance_matrix(tree, 4., output_type='coo_matrix')

    def white(self):
        return self.rng.normal(size=(LAUNCHES,N,3))

    def wave(self, n2):
        n = np.array([v for v in np.ndindex(9,9,9)])-4
        q = (n*n).sum(axis=1)
        n = n[(q > 0) & (q <= n2) & np.array([tuple(v) > (0,0,0) for v in n])]
        w = 1/np.linalg.norm(n, axis=1)
        w /= np.linalg.norm(w)
        a = 2*np.pi/BOX*self.x@n.T
        c, s, z = np.cos(a)*w, np.sin(a)*w, self.rng.normal(size=(2,LAUNCHES,len(n),3))
        return c@z[0]+s@z[1]

    def field(self, R, dim):
        p, m = self.pairs, self.pairs.data < R
        K = coo_matrix(((1-p.data[m]/R)**2,(p.row[m],p.col[m])),shape=(N,N)).tocsr()
        K = K-diags(K.diagonal())+identity(N)
        K = diags(1/np.sqrt(np.asarray(K.multiply(K).sum(axis=1)).ravel()))@K
        return np.array([K@self.rng.normal(size=(N,dim)) for _ in range(LAUNCHES)])

    def mix(self, a, R, dim):
        return a*self.field(R,dim)+np.sqrt(1-a*a)*self.rng.normal(size=(LAUNCHES,N,dim))

    def make(self, name):
        kind, *arg = name.split()
        if kind == 'private':
            return self.white()
        if kind == 'waves':
            return np.sqrt(.5)*(self.wave(int(arg[0]))+self.white())
        R = float(arg[0])
        if kind == 'hops':          # nearby particles hop together in unrelated directions
            return self.white()*np.where(self.field(R,1) > .6, 1., .12)
        heavy = lambda z: z*np.exp(.5*np.linalg.norm(z,axis=-1,keepdims=True))
        if kind == 'vector-L':      # original plan: one shared vector feeds a site's flow
            return heavy(self.mix(.9,R,3))
        if kind == 'length-L':      # revised: shared length, private direction
            return heavy(k.split_input(self.mix(.9,R,1)[...,0], self.white()))
        raise ValueError(name)


NAMES = ['private','waves 1','waves 4','waves 16','vector-L 2.5','vector-L 4','length-L 2.5',
         'length-L 4','hops 2.5','hops 4']
POWER = ['private','waves 1','hops 2.5','length-L 2.5','hops 4']


def job(seed):
    rng = np.random.default_rng([2026,seed])
    x = positions(rng)
    cells, motion = k.cells_at(x,BOX,3), Motion(x,rng)
    packs = k.groups(x,BOX,cells,10,12)
    one, gc = np.ones(len(packs),int), cells[packs[:,0]]
    table, panels = {}, {}
    for name in dict.fromkeys(NAMES+POWER):
        u = motion.make(name)
        g = k.inversion_score(k.filtered_scores(x,u,BOX,packs),one,gc)
        panels[name] = {q: g[q] for q in ('W','D','a1','B_D')}
        if seed < 6:
            r = k.inversion_score((u*u).sum(axis=-1),TYPES,cells)
            v = k.cage(x,u,BOX,12)
            c = k.inversion_score((v*v).sum(axis=-1),TYPES,cells)
            table[name] = [q['W'].mean()/q['D'].mean() for q in (r,c,g)]
    return table, panels, k.geometry(TYPES,cells)['a1'], g['a1'], g['M']


def study(seed, name, panels):
    rng, top = np.random.default_rng([5,seed]), max(p['a1'] for p in panels)
    limits, above = [], np.zeros(2,int)
    for i in range(20):
        s = [panels[j] for j in rng.integers(len(panels),size=80)]
        above += [k.test_xi(s,LAUNCHES,u)['log_e'] >= np.log(100) for u in (1.,top)]
        if i < 5:
            limits.append(k.lower_xi(s,LAUNCHES))
    return name, np.median(limits), *above


if __name__ == '__main__':
    with Pool(6) as pool:
        out = pool.map(job, range(24), chunksize=1)
    print('one-per-cell ceilings: raw %.2f, grouped %.2f. Largest attainable grouped ratio %.2f' %
          (max(o[2] for o in out), max(o[3] for o in out), max(o[4] for o in out)))
    print('\nXi, mean over 6 geometries   raw   cage  grouped')
    for name in NAMES:
        print('%-26s' % name, *('%6.2f' % v for v in np.mean([o[0][name] for o in out if o[0]],axis=0)))
    print('\nGrouped lower 99% limit, mock studies of 80 starts resampled from 24 geometries')
    print('synthetic motion   median of 5   studies above 1   above one-per-cell ceiling')
    with Pool(5) as pool:
        for row in pool.starmap(study, [(i,name,[o[1][name] for o in out]) for i,name in enumerate(POWER)]):
            print('%-18s %9.2f %14d/20 %19d/20' % row)
