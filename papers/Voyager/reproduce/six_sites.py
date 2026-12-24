"""A dependency-free check of the spatial Letter's six-site example.

Run from the archive root with Python 3.11. Compare with results/twin_accuracy.csv.
This independent code uses all 720 permutations, direct return scores and
Poisson/geometric summation. It uses no spectral theorem or Voyager libraries.
The tail bound is for truncation, not floating-point roundoff.
"""
from itertools import permutations
from math import exp, fsum
from functools import lru_cache
from csv import DictWriter, DictReader
from pathlib import Path
import sys

SITES = tuple(range(6))
STATES = list(permutations(SITES))
INDEX = {p: i for i, p in enumerate(STATES)}
EDGES = [(0, 1), (1, 3), (0, 2), (2, 3), (1, 2), (1, 4), (2, 4), (2, 5)]
# Cell of each site in P, Q and the completely resolved observation.
CELLS = [(0, 0, 1, 1, 2, 2), (1, 0, 1, 0, 2, 2), SITES]


def score(pi, cells):
    return sum(1 / cells.count(i) for i, j in zip(cells, (cells[v] for v in pi)) if i == j)


SCORES = [[score(pi, view) for pi in STATES] for view in CELLS]
SCORES += [[s*s for s in view] for view in SCORES]


@lru_cache(maxsize=None)
def next_indices(cycle):
    # pi[i] is the destination of the particle initially at i.
    mapping = dict(zip(cycle, cycle[1:] + cycle[:1]))
    return [INDEX[tuple(mapping.get(v, v) for v in pi)] for pi in STATES]


def iterate(g, extra, max_age):
    if not 0 <= g <= 1 or max_age <= 0:
        raise ValueError("require 0 <= g <= 1 and a positive mean delay")
    edges = EDGES + ([(4, 5)] if extra else [])
    events = [(c, 1 - g if max(c) < 3 else 1.) for c in edges]
    events += [((0, 1, 2), g), ((0, 2, 1), g)]
    rate = fsum(w for _, w in events)
    moves = [(next_indices(c), w/rate) for c, w in events if w > 0]
    prob = [0.] * len(STATES)
    prob[INDEX[SITES]] = 1.
    hist = []
    mu = max_age * rate
    q = mu / (1 + mu)
    pois = exp(-mu)
    while True:
        hist.append([fsum(x*y for x,y in zip(prob, moments)) for moments in SCORES])
        # m terms retained. Ratio of Poisson masses after the next term <= mu/(m+1).
        m = len(hist)
        pois *= mu/m
        if m > mu and max(q**m, pois/(1-mu/(m+1))) <= 1e-18:
            break
        dst = [0.] * len(prob)
        for path, weight in moves:
            for j, mass in zip(path, prob):
                dst[j] += weight * mass
        prob = dst
    return rate, list(zip(*hist))


def moments(series, t, mode):
    rate, hist = series
    mu = t * rate
    if mode == "fixed":
        # Independent event count is Poisson with mean rate times delay.
        weights = [exp(-mu)]
        for m in range(1, len(hist[0])):
            weights.append(weights[-1] * mu/m)
    elif mode == "exponential":
        # The observation clock wins a race against the next event.
        q = mu/(1+mu)
        weights = [(1-q)*q**m for m in range(len(hist[0]))]
    else:
        raise ValueError("unknown mode")
    if abs(fsum(weights)-1) > 2e-13:
        raise ArithmeticError("probability check failed")
    e = [fsum(x*y for x,y in zip(weights, values)) for values in hist]
    return e[:3], [sq-x*x for x,sq in zip(e[:3],e[3:])]


def compute(dense):
    ages = [.05, .35, .8, 1.25, 2.] if dense else [.8]
    for extra in ([0,1] if dense else [0]):
        ref = iterate(0., extra, max(ages))
        for g in ([0.,.17,.4,.87,1.] if dense else [1.]):
            alt = iterate(g, extra, max(ages)) if g else ref
            for t in ages:
                for mode in ("fixed","exponential"):
                    m0,v0 = moments(ref, t, mode)
                    m1,v1 = moments(alt, t, mode)
                    delta = [a-b for a,b in zip(v1,v0)]
                    gap = max(abs(a-b) for a,b in zip(m1,m0))
                    if gap > 5e-13 or abs(v0[0]-v0[1]) > 5e-13:
                        raise ArithmeticError("tracer or reference symmetry check failed")
                    yield dict(extra=extra, strength=g, delay=t, timing=mode, P=delta[0],
                               Q=delta[1], fine=delta[2], max_mean_error=gap, steps=len(alt[1][0]))


if __name__ == "__main__":
    dense = "--grid" in sys.argv
    rows = list(compute(dense))
    table = Path(__file__).resolve().parents[1]/"results/twin_accuracy.csv"
    if table.is_file():
        with table.open() as f:
            ref = {r["timing"]:r for r in DictReader(f) if r["host"]=="split"}
        for r in rows:
            if (r["extra"],r["strength"],r["delay"]) == (0,1.,.8):
                err = max(abs(r[k]-float(ref[r["timing"]][k])) for k in ("P","Q","fine"))
                if err > 5e-12:
                    raise ArithmeticError("six-site benchmark failed")
    out = DictWriter(sys.stdout, fieldnames=list(rows[0]))
    out.writeheader()
    out.writerows(rows)
