"""Reference K3 endpoints and held-out test. NumPy + SciPy. No MD, fitting or data download.
Run 'python k3_tools.py' for synthetic checks, or supply an initial-geometry NPZ for a dry run.
An input NPZ for the dry run must contain box (scalar), types and initial_positions only.
"""
import argparse
import math
import numpy as np
from scipy.spatial.distance import pdist, squareform
from scipy.spatial import cKDTree
from scipy.special import chdtri, logsumexp, ndtr
from scipy.stats import kendalltau
from fractions import Fraction
from collections import Counter


def cells_at(x, box, side):
    ij = np.floor(np.mod(x, box) * side / box).astype(int) % side
    return np.ravel_multi_index(ij.T, (side,) * x.shape[1])


def cage(x, u, box, k):
    """u has shape (launch, particle, component). Excludes the center."""
    x = np.mod(x, box)
    dist, idx = cKDTree(x, boxsize=box).query(x, k=k + 1)
    if not (np.all(dist[:, 1] > 0) and np.all(idx[:, 0] == np.arange(len(x)))):
        raise ValueError("Coincident points or invalid self index")
    return u - u[:, idx[:, 1:]].mean(axis=2)


def basis(x, box):
    a = x * (2*np.pi/box)
    return np.column_stack((np.ones(len(x)), np.sin(a), np.cos(a)))


def groups(x, box, cells, size, seed):
    """Greedy within-cell packs, ordered by seeded center priority, nearest unused first."""
    rng = np.random.default_rng(seed)
    packs = []
    for b in np.unique(cells):
        ids = rng.permutation(np.flatnonzero(cells == b))
        while len(ids) >= size:
            dx = x[ids] - x[ids[0]]
            dx -= box*np.rint(dx/box)
            pick = np.argsort(np.sum(dx*dx, axis=1), kind="stable")[:size]
            packs.append(ids[pick])
            ids = np.delete(ids, pick)
    if not packs:
        raise ValueError("No complete groups")
    return np.array(packs)


def filtered_scores(x, u, box, packs):
    """One score per nonoverlapping group. Use only additive displacements for the exact null."""
    if np.unique(packs).size != packs.size:
        raise ValueError("Overlapping groups")
    phi = basis(x, box)[packs]
    g, p = phi.shape[1:]
    if g <= p or np.max(np.linalg.cond(phi)) > 1e8:
        raise ValueError("Field basis not numerically resolved")
    q = np.linalg.qr(phi, mode='reduced')[0]
    v = u[:, packs]
    r = v - q @ (q.transpose(0, 2, 1) @ v)
    return (r*r).sum(axis=(-1, -2))/(v.shape[-1]*(g-p))


def geometry(types, cells):
    """Use max over starts of a1 and B_D. Ceil star norm upwards on 1e-6 grid."""
    labels, ci = np.unique(cells, return_inverse=True)
    B = len(labels)
    if B < 2:
        raise ValueError("Need more than one occupied cell")
    c = np.zeros(B)
    m = np.zeros(B)
    bound = 0.
    lam = {}
    for t in np.unique(types):
        sizes = np.bincount(ci[types == t], minlength=B)
        if np.count_nonzero(sizes) < 2:
            continue
        n = int(sizes.sum())
        p = sizes/n
        # SM S1: star with smallest occupied center has the highest root.
        freq=Counter(int(v) for v in sizes if v)
        freq[min(freq)] -= 1
        lo, hi = 999999, 2000001
        while hi-lo > 1:
            mid = (lo+hi)//2
            secular = sum(Fraction(cnt*v*1000000,mid*n-v*1000000)
                          for v,cnt in freq.items() if cnt)
            if secular > 1:
                lo = mid
            else:
                hi = mid
        a=hi/1e6
        lam[t] = a
        c = np.maximum(c, p/a)
        m += sizes/a
        bound += a*(n*n-sizes@sizes)/(2*n)
    if not lam:
        raise ValueError("No eligible comparisons")
    return dict(a1=float(min(B, c.sum()+B*c.max(), m.max())),
                B_D=math.ceil(bound), M=float(m.max()), L1=float(c.sum()),
                rho=float(c.max()), lam=lam)


def reach_ceiling(geo, h):
    """Ceiling when each input has at most h final recipients in all and one per cell.
    h=1 (private inputs) gives 1. h = number of occupied cells gives a1.
    """
    if h < 1:
        raise ValueError("Reach must be at least one")
    return float(min(h, geo['L1']+h*geo['rho'], geo['M'], geo['a1']))


def score(scores, types, cells):
    """All unordered pairs in np.triu_indices(L,1) order. Particle index resolves ties.
    Simple audit implementation. For large systems use a compiled inversion counter.
    """
    L, N = scores.shape
    if not np.isfinite(scores).all() or N != len(types) or N != len(cells) or L < 2:
        raise ValueError("Invalid score panel")
    geo = geometry(types, cells)
    bins, b = np.unique(cells, return_inverse=True)
    i, j = np.triu_indices(L, 1)
    D, Q = np.zeros((2, len(i)))
    maps = {}
    for t, a in geo['lam'].items():
        ids = np.flatnonzero(types == t)
        n = len(ids)
        r = np.argsort(np.argsort(scores[:, ids], axis=1, kind='stable'), axis=1)
        c = b[ids]
        Y = np.zeros((L, len(bins)))
        for l in range(L):
            Y[l] = np.bincount(c, weights=(r[l]+.5)/n, minlength=len(bins))
        maps[t] = Y
        # U[l,i,b] = how many sites in cell b the i-th site outranks, excluding own cell
        U = np.zeros((L, n, len(bins)))
        K = np.zeros(len(i))
        for k in np.unique(c):
            src = np.flatnonzero(c == k)
            dst = np.flatnonzero(c != k)
            win = r[:, dst, None] > r[:, None, src]
            U[:, dst, k] = win.sum(axis=-1)
            K += pdist(win.reshape(L, -1), metric='hamming') * len(src)*len(dst)/2
        K = np.rint(K)
        A = pdist(U.sum(2), metric='sqeuclidean')
        B = pdist(U.reshape(L,-1), metric='sqeuclidean')
        Q += (A+B-2*K)/n**2
        D += a*K/n
    W = pdist(sum(maps.values()), metric='sqeuclidean')
    assert Q.min() >= -1e-10 and D.max() <= geo['B_D']+1e-9
    return dict(W=W, D=D, Q=Q, R=W-Q, maps=maps, **geo)


def inversion_score(scores, types, cells):
    """Memory-saving path for W,D and retrieval. Does not compute Q or F.
    Counts Kendall inversions across the species, subtracting each within-cell count.
    """
    if not np.isfinite(scores).all():
        raise ValueError("Invalid score panel")
    L, N = scores.shape
    geo = geometry(types, cells)
    bins, b = np.unique(cells, return_inverse=True)
    i, j = np.triu_indices(L, 1)
    D = np.zeros(len(i))
    maps = {}
    def counts(r):
        n = r.shape[1]
        if n < 2:
            return np.zeros(len(i))
        return np.rint([(1-kendalltau(r[x],r[y],method="asymptotic").statistic)*n*(n-1)/4
                        if n > 2 else int((r[x,0]<r[x,1])!=(r[y,0]<r[y,1])) for x,y in zip(i,j)])
    for t,a in geo['lam'].items():
        ids=np.flatnonzero(types==t)
        n=len(ids)
        r=np.argsort(np.argsort(scores[:,ids],axis=1,kind='stable'),axis=1)
        c=b[ids]
        maps[t]=np.array([np.bincount(c,weights=(row+.5)/n,minlength=len(bins)) for row in r])
        K=counts(r)
        for k in np.unique(c):
            K-=counts(r[:,c==k])
        assert np.all(K>=0)
        D+=a*K/n
    W=pdist(sum(maps.values()),metric='sqeuclidean')
    return dict(W=W,D=D,maps=maps,**geo)


def retrieval(A, B):
    """Expected hits under uniform tie splitting and permutation loss in mean W."""
    a = A-A.mean(axis=0)
    b = B-B.mean(axis=0)
    S = a@b.T
    mask = S == S.max(axis=1, keepdims=True)
    return float((np.diag(mask)/mask.sum(axis=1)).sum()), 4*np.trace(S)/(len(S)-1)


def split_input(g, v):
    """Standard normal vectors with separately controlled length and direction.
    g: (...) standard normal scalars setting the length. v: (...,d) standard normal vectors
    setting the direction. If g[i] is independent of v[i] at each site, every site's output is
    exactly N(0, I_d), whatever the dependence of g or of v between sites.
    """
    d = v.shape[-1]
    radius = np.sqrt(chdtri(d, ndtr(-np.asarray(g))))
    return radius[..., None]*v/np.linalg.norm(v, axis=-1, keepdims=True)


def match_indices(nstarts, L, seed=231207, repeats=32):
    if L%2:
        raise ValueError("Even number of launch rows required")
    rng = np.random.default_rng(seed)
    lookup = squareform(np.arange(L*(L-1)//2))
    z = np.array([rng.permutation(L) for _ in range(nstarts*repeats)]).reshape(nstarts,repeats,L//2,2)
    return lookup[z[...,0], z[...,1]]


def log_evalue(increment, indices, bets=(.25,.5,.9,1.)):
    """Rows are starts. Columns are all launch pairs. Common denominator and bet across starts."""
    if increment.min() < -1-1e-12:
        raise ValueError("Invalid bound")
    y = np.maximum(increment, -1)[np.arange(len(increment))[:, None, None], indices]
    def fixed(b):
        with np.errstate(divide='ignore'):
            logp = np.log1p(b*y).sum(axis=2)
        return (logsumexp(logp, axis=1)-np.log(indices.shape[1])).sum()
    return float(logsumexp([fixed(b) for b in bets])-np.log(len(bets)))


def test_xi(panels, L, threshold=None, seed=231207):
    """One frozen analysis, independent starts and iid launches at fixed elapsed time."""
    W, D = (np.stack([p[k] for p in panels]) for k in ('W','D'))
    if W.shape[1] != L*(L-1)//2 or D.sum() == 0 or W.sum()==0:
        raise ValueError("Wrong panel dimensions or zero denominator")
    a = max(p['a1'] for p in panels)
    u = a if threshold is None else threshold
    B = max(p['B_D'] for p in panels)
    idx = match_indices(len(panels), L, seed)
    F=float(1-sum(p['Q'].sum() for p in panels)/W.sum()) if all('Q' in p for p in panels) else None
    return dict(Xi=float(W.sum()/D.sum()), F=F,
                a1=a, u=u, log_e=log_evalue((W/u-D)/B, idx))


def lower_xi(panels, L, alpha=.01, seed=231207):
    """Inversion at one frozen endpoint. Returns zero when there is no positive bound."""
    point=test_xi(panels,L,seed=seed)
    def passes(u):
        return test_xi(panels,L,u,seed)['log_e'] >= -math.log(alpha)
    low, high=0.,max(1.,point['Xi'])
    while passes(high):
        high*=2
    for _ in range(48):
        mid=(low+high)/2
        if passes(mid):
            low=mid
        else:
            high=mid
    return low


def paired_log_interval(x, coeff, alpha=.01, repeats=20000, seed=231208):
    """Approximate one-sided lower and upper limits for a product of mean powers.
    Each row contains the panel means at one independent starting structure.
    Pass [W_MD,D_MD,W_wave,D_wave] with powers [1,-1,-1,1] for the cage contrast,
    or [model,MD] with [1,-1] for one equivalence component. Use identical row
    ordering and the same seed across all components of a joint decision.
    """
    x, coeff = np.asarray(x, dtype=float), np.asarray(coeff, dtype=float)
    if (x.ndim != 2 or len(x) < 3 or coeff.shape != (x.shape[1],)
            or not np.isfinite(x).all() or (x < 0).any()
            or not np.isfinite(coeff).all() or not 0 < alpha < .5 or repeats < 1):
        raise ValueError("Invalid input to paired inference")
    n = len(x)
    def estimate(arr):
        means = arr.mean(axis=-2)
        if np.any(means <= 0):
            raise ValueError("Zero bootstrap mean. Comparison inconclusive.")
        influence = (arr / means[..., None, :]) @ coeff
        sd = influence.std(axis=-1, ddof=1)/np.sqrt(n)
        if np.any(sd <= 1e-14):
            raise ValueError("Degenerate standard error. Comparison inconclusive.")
        return np.log(means) @ coeff, sd
    theta, se = estimate(x)
    rng = np.random.default_rng(seed)
    t = np.empty(repeats)
    for i in range(0, repeats, 256):
        k = min(repeats-i, 256)
        est, err = estimate(x[rng.integers(n, size=(k,n))])
        t[i:i+k] = (est-theta)/err
    lo, hi = np.quantile(t, [alpha, 1-alpha])
    return dict(ratio=float(np.exp(theta)), lower=float(np.exp(theta-hi*se)),
                upper=float(np.exp(theta-lo*se)))


def check():
    # Independent exact two-cell example. Pair means for finite panels differ from iid
    # population expectations by the same factor for W and D.
    from itertools import product
    t = np.ones(4, int)
    c = np.array([0,1,0,1])
    for parity, target in [(1,2/3),(-1,1/3)]:
        raw = np.array([[2+i,3+j,12+k,13+l] for i,j,k,l in product([-1,1],repeat=4) if i*j*k*l==parity])
        panel = score(raw,t,c)
        assert np.isclose(panel['W'].sum()/panel['D'].sum()*panel['lam'][1],target)
    # Compare Q and R with literal ordered edge products.
    rng = np.random.default_rng(15)
    c = np.arange(15)%3
    t = np.arange(15)%2
    raw = rng.integers(0,5,(6,15))
    panel = score(raw,t,c)
    for h,(i,j) in enumerate(zip(*np.triu_indices(6,1))):
        edges = {}
        changes = 0.
        for a,b in zip(*np.triu_indices(15,1)):
            if c[a]==c[b] or t[a]!=t[b]: continue
            d = int(raw[i,a]>raw[i,b])-int(raw[j,a]>raw[j,b])
            n = (t==t[a]).sum()
            edges[(a,b)] = d*(np.eye(3)[c[a]]-np.eye(3)[c[b]])/n
            changes += d*d*panel['lam'][t[a]]/n
        r = sum(x@y for k,x in edges.items() for l,y in edges.items() if not set(k)&set(l))
        assert np.allclose([r,sum(edges.values())@sum(edges.values()),changes],[panel['R'][h],panel['W'][h],panel['D'][h]])
    assert abs(log_evalue(np.zeros((4,15)),match_indices(4,6))) < 1e-12
    assert np.allclose(inversion_score(raw,t,c)['D'],panel['D'])
    for _ in range(10):
        c=rng.integers(0,5,34)
        t=rng.integers(0,3,34)
        v=rng.normal(size=(8,34))
        p,q=score(v,t,c),inversion_score(v,t,c)
        assert np.allclose(p['D'],q['D']) and np.allclose(p['W'],q['W'])
        for k,la in p['lam'].items():
            w=np.bincount(c[t==k]); w=w[w>0]/w.sum()
            eye=np.eye(len(w))
            top=max(np.linalg.eigvalsh(((eye-e).T*w)@(eye-e))[-1] for e in eye)
            assert -1e-10<=la-top<1.001e-6
    z=lower_xi([p]*8,8)
    assert z>0 and abs(test_xi([p]*8,8,z)['log_e']-np.log(100))<1e-6
    x = rng.lognormal(0, .2, size=(80,4))
    out = paired_log_interval(x, [1,-1,-1,1])
    w,d,u,v = x.mean(axis=0)
    assert out['lower'] < out['ratio'] < out['upper'] and np.isclose(out['ratio'],w/d/(u/v))
    inv = paired_log_interval(x, [-1,1,1,-1])
    assert np.isclose(inv['upper']*out['lower'],1.)
    # Reach ceilings, and exact single-site normality of the split length/direction input.
    assert reach_ceiling(p,1) == 1. and np.isclose(reach_ceiling(p,len(np.unique(c))),p['a1'])
    s = split_input(rng.normal(size=200000), rng.normal(size=(200000,3)))
    assert abs(s.mean()) < .01 and np.allclose(np.cov(s.T), np.eye(3), atol=.02)
    assert abs((s**4).mean()-3) < .06
    print("PASS: parity, literal decomposition, ties, inversion count, star norms, e-value, inversion, bootstrap algebra, reach ceilings and split inputs.")


def demo(x, box, t, side, seed=12):
    rng = np.random.default_rng(seed)
    c = cells_at(x,box,side)
    raw = geometry(t,c)
    d=x.shape[1]
    packs = groups(x,box,c,2*d+4,seed)
    gc = c[packs[:,0]]
    assert np.all(c[packs]==gc[:,None])
    pg = geometry(np.ones(len(gc)),gc)
    print("N, cells, a1, B_D",len(x),side**d,raw['a1'],raw['B_D'])
    print("groups, per-cell range, grouped a1, M",len(gc),[int(np.bincount(gc).min()),int(np.bincount(gc).max())],pg['a1'],pg['M'])
    v = rng.normal(size=(8,len(x),d))
    wave = basis(x,box) @ rng.normal(size=(8,2*d+1,d))
    y = filtered_scores(x, v, box, packs)
    z = filtered_scores(x, v+wave, box, packs)
    print("max group score change after first-shell injection", np.max(abs(y-z)))
    assert np.allclose(y,z,atol=1e-10,rtol=0)


if __name__ == '__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('geometry',nargs='?')
    f=arg.parse_args().geometry
    check()
    rng=np.random.default_rng(2026)
    demo(rng.random((2000,3))*12.,12.,np.arange(2000)%10<3,3)
    if f:
        with np.load(f,allow_pickle=False) as z:
            demo(z['initial_positions'],float(z['box']),z['types'],4)
